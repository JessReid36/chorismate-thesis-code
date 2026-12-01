#!/usr/bin/env python3
"""cs6_d62b.py - reads the two chains of STAGE 6, DIAGNOSTIC 62, round 1 (the control, free and held), under
STAGE6_DIAGNOSTIC62_20261130.txt: R62.4 the TS, R62.5 the path, R62.6 the control's numbers, R62.9 the load on the anchors.

   python3 cs6_d62b.py --res <results repo> --code <code repo> --prereg <the text> --result <file> --tsv <file>

Round 1 relaxes no design: no lowering and no fraction is formed here. The first part (the route, the hold's own share, the
two reactants) is read by cs6_d62a.py and must be committed before this reader runs; if its route is not the same, no chain
is read (R62.1: "nothing else is read").

GATES (a gate that fails writes nothing): the text by sha256; every program used committed and unmodified; the committed
prepare program forms d62's committed inputs again; the Hessian routine (below; it is tested before the first part is asked
for, so that a trial on the inputs alone already tests it); the first part committed, and the committed cs6_d62a.py run again gives
the committed result's last paragraph; every output echoes the input beside it; every link of a chain is, byte for byte, the
file the step before it left (formed again here); item D at the TS (1e-6 Eh); the Hessian routine reproduces the list ORCA
printed for the committed control Hessian of relax/S6-C (section 11 of the text; 0.10 cm-1, the largest difference on that
file being 0.072); in the held arm no anchor and no sphere moved (1e-6 A) and ORCA's fixed atoms are 4, 15 and 23 alone; and
what this reader counts and tells apart equals what the in-job program recorded, the two being separate implementations.
The in-job program's words decide nothing here: every number is read anew from the outputs.

Readings of the text that are made here for the control, which carries no charges (each is stated in the result):
section 4 (d) compares bonds with the frame-42436 structure of the same kind (R, TS, product); section 4 (e) asks a
detachment energy above zero with the monoanion's last analysis STABLE at both levels; B is formed from the single points on
the last geometries, the form both levels share, and the optimisation's own last energy is printed beside it.
Helpers are loaded from the committed cs6_d62a.py. Needs numpy."""
import argparse, csv, glob, importlib.util, os, re, subprocess, sys, tempfile, textwrap

PIN_PREREG = "c9b11ea130bff7c6c6e61def7cd0565949c604a824d6a02149d359d7e1ca532a"
S6REL = "phase2.2/cs_stage6"
DIR = "d62"
PRE = "STAGE6_DIAGNOSTIC62_20261130.txt"
USES = ("cs6_d62b.py", "cs6_d62a.py", "cs6_d62_prepare.py", "cs6_d62_stage.py", "cs6_d40.py", "cs6_d33b.py", "cs6_d56.py", "wp4_analyse.py", "cs5_grid.py")
NSUB = 24
GATE_D = 1e-6                         # Eh (section 0, item D)
R_BRK_MAX, R_FRM_MIN = 1.80, 2.40     # A, P5's distances
INTEGRITY, COLLAPSE = 0.15, 1.2       # A (section 4, d; STAGE6_CRITERIA)
COUNTED = 20.0                        # cm-1 (P4)
HESS_TOL = 0.10                       # cm-1: this reader's wavenumbers against ORCA's printed list for relax/S6-C (largest difference there 0.072)
MOVE_TOL = 1e-6                       # A
WAVE = 5140.487                       # sqrt(Eh / (bohr^2 amu)) as a wavenumber, cm-1
BRK, FRM = (7, 8), (0, 12)            # O7-C8, C0-C12
DIH = (7, 8, 17, 19)
HESS_REF = "relax/S6-C/TS_opt2"
W = 100


def load(path, name):
    spec = importlib.util.spec_from_file_location(name, path)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def hess_file(np, p):
    """(Hessian in Eh/bohr^2, masses in amu, places in bohr, elements) of an ORCA Hessian file; None if unreadable"""
    try:
        L = open(p).read().split("\n")
        i = [k for k, l in enumerate(L) if l.strip() == "$hessian"][0]
        n = int(L[i + 1].split()[0])
        H = np.full((n, n), np.nan)
        k = i + 2
        while True:
            cols = [int(x) for x in L[k].split()]
            for r in range(n):
                f = L[k + 1 + r].split()
                if int(f[0]) != r or len(f) != len(cols) + 1:
                    return None
                H[r, cols] = [float(v) for v in f[1:]]
            k += n + 1
            if cols[-1] == n - 1:
                break
        j = [k for k, l in enumerate(L) if l.strip() == "$atoms"][0]
        na = int(L[j + 1].split()[0])
        A = [L[j + 2 + q].split() for q in range(na)]
        if np.isnan(H).any() or n != 3 * na:
            return None
        return H, np.array([float(x[1]) for x in A]), np.array([[float(v) for v in x[2:5]] for x in A]), [x[0] for x in A]
    except (ValueError, IndexError, OSError):
        return None


def wavenumbers(np, ev):
    return np.sort(np.sign(ev) * np.sqrt(np.abs(ev)) * WAVE)


def weighted(np, H, M):
    m = np.repeat(M, 3)
    Hm = H / np.sqrt(np.outer(m, m))
    return 0.5 * (Hm + Hm.T)


def block_wavenumbers(np, H, M, atoms):
    """the atoms' own block of the Hessian, mass-weighted, nothing projected out"""
    idx = [3 * q + c for q in atoms for c in range(3)]
    return wavenumbers(np, np.linalg.eigvalsh(weighted(np, H, M)[np.ix_(idx, idx)]))


def projected_wavenumbers(np, H, M, X):
    """the whole Hessian, mass-weighted, with the three translations and three rotations projected out: 3N - 6 values"""
    n = len(M)
    R = X - (M[:, None] * X).sum(0) / M.sum()
    D = []
    for c in range(3):
        v = np.zeros((n, 3))
        v[:, c] = np.sqrt(M)
        D.append(v.ravel())
    for c in range(3):
        e = np.zeros(3)
        e[c] = 1.0
        D.append((np.cross(e, R) * np.sqrt(M)[:, None]).ravel())
    Q, _ = np.linalg.qr(np.array(D).T)
    P = np.eye(3 * n) - Q @ Q.T
    w = wavenumbers(np, np.linalg.eigvalsh(P @ weighted(np, H, M) @ P))
    return np.sort(np.delete(w, np.argsort(np.abs(w))[:6]))


def orca_list(t):
    """the last list of frequencies ORCA printed in an output; None if there is none"""
    k = t.rfind("VIBRATIONAL FREQUENCIES")
    if k < 0:
        return None
    F = []
    for l in t[k:].split("\n")[1:]:
        m = re.match(r"^\s*(\d+):\s+(-?\d+\.\d+) cm\*\*-1", l)
        if m:
            F.append(float(m.group(2)))
        elif F and not l.strip():
            break
    return F


def fixed_atoms(t):
    L = t.split("\n")
    for i, l in enumerate(L):
        if l.startswith("Fixed atoms used in optimizer"):
            a = [int(x) for x in l.split("...", 1)[1].split()]
            j = i + 1
            while j < len(L) and L[j].strip() and all(x.isdigit() for x in L[j].split()):
                a += [int(x) for x in L[j].split()]
                j += 1
            return a
    return None


def num(pattern, t):
    m = re.search(pattern, t, re.M)
    return int(m.group(1)) if m else None


def record(d):
    """the in-job program's record of a step, as written; {} if there is none"""
    p = os.path.join(d, "STAGE_RESULT.txt")
    if not os.path.isfile(p):
        return {}
    return dict(l.split("=", 1) for l in open(p).read().split("\n") if "=" in l)


def main():
    ap = argparse.ArgumentParser()
    for x in ("res", "code", "prereg", "result", "tsv"):
        ap.add_argument("--" + x, required=True)
    a = ap.parse_args()
    S6 = os.path.join(a.res, S6REL)
    D = os.path.join(S6, DIR)
    P2 = os.path.join(a.code, "phase2.2")

    # ---- gate 1: the text, the programs, the inputs
    for f in USES:
        q = subprocess.run(["git", "-C", a.code, "diff", "--quiet", "HEAD", "--", "phase2.2/" + f])
        r = subprocess.run(["git", "-C", a.code, "cat-file", "-e", "HEAD:phase2.2/" + f], stderr=subprocess.DEVNULL)
        if q.returncode or r.returncode:
            print("THE READER STOPPED AT A GATE: %s is not committed, or differs from its committed version.\nNothing was written." % f)
            sys.exit(1)
    a1 = load(os.path.join(P2, "cs6_d62a.py"), "a1")
    stop, rd, sha, dist = a1.stop, a1.rd, a1.sha, a1.dist
    if not os.path.isfile(a.prereg) or sha(a.prereg) != PIN_PREREG:
        stop("the pre-registration given is not the committed %s." % PRE)
    try:
        import numpy as np
    except ImportError:
        stop("numpy is not installed; this reader needs it.")
    prep, d40, d33b, d56, w4 = (load(os.path.join(P2, f), n) for f, n in (
        ("cs6_d62_prepare.py", "prep"), ("cs6_d40.py", "d40"), ("cs6_d33b.py", "d33b"), ("cs6_d56.py", "d56"), ("wp4_analyse.py", "w4")))
    H2K = d56.H2K
    if a1.cmp_bytes(os.path.join(P2, "cs6_d62_stage.py"), os.path.join(D, "cs6_d62_stage.py")) is False:
        stop("d62/cs6_d62_stage.py is not the in-job program of the code repository.")
    try:
        F = prep.build(S6)
    except AssertionError as e:
        stop("the committed prepare program does not form d62/ from the committed files: %s" % e)
    tracked = subprocess.run(["git", "-C", a.res, "ls-files", S6REL], stdout=subprocess.PIPE, check=True).stdout.decode().split("\n")
    tracked = set(os.path.relpath(t, S6REL) for t in tracked if t)
    for p in sorted(F):
        if DIR + "/" + p not in tracked or rd(os.path.join(D, p)) != F[p]:
            stop("d62/%s is not committed, or is not the file the committed prepare program forms from the committed files." % p)

    # ---- gate 6: the Hessian routine on the committed control Hessian of relax/S6-C
    ref = hess_file(np, os.path.join(S6, HESS_REF, "job.hess"))
    lst = orca_list(rd(os.path.join(S6, HESS_REF, "job.out"))) if os.path.isfile(os.path.join(S6, HESS_REF, "job.out")) else None
    if ref is None or not lst:
        stop("the committed %s holds no Hessian file and printed list to test the Hessian routine on." % HESS_REF)
    mine, theirs = projected_wavenumbers(np, ref[0], ref[1], ref[2]), np.sort(np.array([x for x in lst if x != 0.0]))
    if len(mine) != len(theirs) or float(np.abs(mine - theirs).max()) > HESS_TOL:
        stop("the Hessian routine does not reproduce the list ORCA printed for %s (limit %.2f cm-1)." % (HESS_REF, HESS_TOL))
    hess_err = float(np.abs(mine - theirs).max())

    # ---- gate 2: the first part is committed and reads as it was read
    firsts = sorted(t for t in tracked if re.match(r"^STAGE6_DIAGNOSTIC62_ROUND1A_RESULT_\d{8}\.txt$", t))
    if DIR + "/HPC_MANIFEST_a.sha256" not in tracked or len(firsts) != 1:
        stop("the first part of round 1 is not committed in the results repository (its manifest and exactly one ROUND1A result). It is harvested and committed first.")
    last_par = lambda text: " ".join(text.strip().split("\n\n")[-1].split())
    par_a = last_par(rd(os.path.join(S6, firsts[0])))
    tmp = tempfile.mkdtemp(prefix="cs6_d62b_")
    again = subprocess.run([sys.executable, os.path.join(P2, "cs6_d62a.py"), "--res", a.res, "--code", a.code, "--prereg", a.prereg,
                            "--result", os.path.join(tmp, "a.txt"), "--tsv", os.path.join(tmp, "a.tsv")], stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    if again.returncode or not os.path.isfile(os.path.join(tmp, "a.txt")):
        stop("the committed cs6_d62a.py, run again on the committed first part, stopped: %s" % " ".join(again.stdout.decode(errors="replace").split())[-300:])
    if last_par(rd(os.path.join(tmp, "a.txt"))) != par_a:
        stop("the committed cs6_d62a.py, run again, does not give the last paragraph of the committed %s." % firsts[0])
    route_same = par_a.startswith("R62.1: THE ROUTE IS THE SAME")
    word_r0 = {s: (re.search(r"R62\.3 %s: ([A-Z ]+)\." % s, par_a).group(1) if re.search(r"R62\.3 %s: ([A-Z ]+)\." % s, par_a) else "NOT READ") for s in ("F_R0", "H_R0")}

    P = lambda s, ind=0: "\n".join(textwrap.wrap(" ".join(s.split()), W, initial_indent=" " * ind, subsequent_indent=" " * ind, break_long_words=False))
    head = subprocess.run(["git", "-C", a.res, "rev-parse", "HEAD"], stdout=subprocess.PIPE).stdout.decode().strip()
    L = ["STAGE 6 - DIAGNOSTIC 62 - ROUND 1, THE CHAINS - RESULT", "The control's transition state, path and barrier, free and held", "=" * W, "",
         P("Read by cs6_d62b.py under %s (sections 4 and 5), which was committed with the inputs before any job was submitted. Round 1 relaxes no design: no lowering and no fraction left is formed here." % PRE),
         "   results repository at %s" % head[:12]]
    for f in ("cs6_d62b.py", "cs6_d62a.py", "cs6_d62_prepare.py", "cs6_d62_stage.py"):
        L.append("   %-22s sha256 %s" % (f, sha(os.path.join(P2, f))))
    L.append("")
    rows, summary = [], []

    def finish():
        L.extend(["=" * W, "WHAT THIS IS NOT (sections 5 and 10 of the pre-registration, in short; its own words govern)", "=" * W, "",
                  P("The control carries no charges, so nothing here says what a design does. Section 10 on the held arm: \"TOWARD A LOWER BARRIER than a free substrate and than a softer hold; a model beside the free arm, never in its place.\" In vacuo, one frame. R62.9 decides nothing. By R62.13 nothing here is quoted as a result, and no design is kept or dropped on it (A13.4 item 5)."), "",
                  P(" ".join(summary))])
        with open(a.result, "w") as f:
            f.write("\n".join(L) + "\n")
        cols = ["run", "arm", "kind", "status", "cycles", "E_Eh", "stability_last", "counted_imaginary", "note"]
        with open(a.tsv, "w") as f:
            f.write("\t".join(cols) + "\n" + "".join("\t".join(str(r.get(c, "")) for c in cols) + "\n" for r in rows))
        print("\n".join(L))

    if not route_same:
        L += [P("THE CHAINS ARE NOT READ. The committed result of the first part ends: \"%s\" R62.1 has nothing else read unless the route is the same." % par_a), ""]
        summary.append("The chains are not read: the first part's committed result does not say that the route is the same (R62.1).")
        finish()
        return

    # ---- the steps, and gates 3, 4, 7
    steps = [l.split("\t") for l in F["STEPS.tsv"].split("\n")[1:] if l]
    sps = [n for n, _ in prep.SPS]
    out = lambda s: os.path.join(D, s, "job.out")
    has = lambda s: os.path.isfile(out(s))
    text = {s[0]: (rd(out(s[0])) if has(s[0]) else None) for s in steps}
    for s in steps:
        if a1.echo_ok(os.path.join(D, s[0])) is False:
            stop("%s/job.out does not echo the committed job.inp beside it." % s[0])

    def same(p, q, what):
        if not os.path.isfile(p) or not os.path.isfile(q) or a1.cmp_bytes(p, q) is False:
            stop("a link of the chain: %s." % what)

    def p5(X):
        br, fo = dist(X[BRK[0]], X[BRK[1]]), dist(X[FRM[0]], X[FRM[1]])
        return br, fo, ("reactant" if br <= R_BRK_MAX and fo >= R_FRM_MIN else "product" if fo <= R_BRK_MAX and br >= R_FRM_MIN else "neither")

    def held_move(p, q, nat):
        _, X, _ = a1.xyz_file(p)
        _, Y, _ = a1.xyz_file(q)
        if len(X) < nat or len(Y) < nat:
            return None
        return max(dist(X[i], Y[i]) for i in list(prep.ANCHORS) + list(range(NSUB, nat)))

    ends = {}
    for arm, long in (("F", "free"), ("H", "held")):
        ts, tf, irc, rr, rf, pp = (arm + x for x in ("_ts", "_tsfreq", "_irc", "_rirc", "_rircfreq", "_pirc"))
        j = lambda s, f: os.path.join(D, s, f)
        if has(tf):
            same(j(tf, "start.xyz"), j(ts, "job.xyz"), "%s/start.xyz is not %s/job.xyz" % (tf, ts))
        if has(rf):
            same(j(rf, "start.xyz"), j(rr, "job.xyz"), "%s/start.xyz is not %s/job.xyz" % (rf, rr))
        if has(irc):
            same(j(irc, "start.xyz"), j(tf, "start.xyz"), "%s/start.xyz is not %s/start.xyz" % (irc, tf))
            same(j(irc, "freq.hess"), j(tf, "job.hess"), "%s/freq.hess is not %s/job.hess" % (irc, tf))
            e = {}
            for k in ("F", "B"):
                p = j(irc, "job_IRC_%s.xyz" % k)
                if os.path.isfile(p):
                    e[k] = p5(a1.xyz_file(p)[1]) + (p,)
            side, how = {}, None
            if len(e) == 2:
                kinds = sorted(v[2] for v in e.values())
                if kinds == ["product", "reactant"]:
                    side, how = {v[2][0]: k for k, v in e.items()}, "P5's distances"
                elif e["F"][0] != e["B"][0]:
                    sh = min(e, key=lambda k: e[k][0])
                    ot = "B" if sh == "F" else "F"
                    if e[sh][1] > e[ot][1]:
                        side, how = {"r": sh, "p": ot}, "the shorter O7-C8 and the longer C0-C12; P5's distances are not reached at both ends"
            ends[arm] = (e, side, how)
            for x, nxt in (("r", rr), ("p", pp)):
                if os.path.isfile(j(irc, "%s_start.xyz" % x)):
                    if x not in side:
                        stop("%s/%s_start.xyz exists, but this reader cannot tell the IRC's ends apart." % (irc, x))
                    same(j(irc, "%s_start.xyz" % x), e[side[x]][3], "%s/%s_start.xyz is not the end job_IRC_%s.xyz" % (irc, x, side[x]))
                if has(nxt):
                    same(j(nxt, "start.xyz"), j(irc, "%s_start.xyz" % x), "%s/start.xyz is not %s/%s_start.xyz" % (nxt, irc, x))
        for s in (ts, rr, pp):
            for n in sps:
                d = j(s, "sp_" + n)
                if not os.path.isdir(d):
                    continue
                px = j(s, "job.xyz")
                if not os.path.isfile(os.path.join(d, "job.inp")) or rd(os.path.join(d, "job.inp")) != F["sp_templates/%s.inp" % n]:
                    stop("%s/sp_%s/job.inp is not the committed sp_templates/%s.inp." % (s, n, n))
                want = None
                if os.path.isfile(px):
                    want = "%d\n%s: the 24 atoms of its last geometry (job.xyz), lines as ORCA wrote them\n" % (NSUB, s) + "".join("%s\n" % l for l in rd(px).split("\n")[2:2 + NSUB])
                if want is None or not os.path.isfile(os.path.join(d, "substrate.xyz")) or rd(os.path.join(d, "substrate.xyz")) != want:
                    stop("%s/sp_%s/substrate.xyz is not the 24 atoms of %s/job.xyz." % (s, n, s))
                if a1.echo_ok(d) is False:
                    stop("%s/sp_%s/job.out does not echo its job.inp." % (s, n))
        if arm == "H":
            for s in (ts, rr, pp):
                if has(s):
                    fa = fixed_atoms(text[s])
                    if fa != list(prep.ANCHORS):
                        stop("%s: ORCA's fixed atoms in the optimiser are %s, not 4, 15 and 23 alone." % (s, "not named" if fa is None else " ".join(str(x) for x in fa)))
                    if os.path.isfile(j(s, "job.xyz")):
                        mv = held_move(j(s, "job.xyz"), j(s, "start.xyz"), NSUB + 1)
                        if mv is None or mv > MOVE_TOL:
                            stop("%s: an anchor or the sphere is not where it started (%s A; limit 1e-6)." % (s, "unreadable" if mv is None else "%.1e" % mv))
            if has(irc):
                for k, v in ends[arm][0].items():
                    mv = held_move(v[3], j(irc, "start.xyz"), NSUB + 1)
                    if mv is None or mv > MOVE_TOL:
                        stop("%s: an anchor or the sphere moved along the IRC (end %s: %s A; limit 1e-6)." % (irc, k, "unreadable" if mv is None else "%.1e" % mv))

    # ---- gate 5: item D at the TS
    d56e = {r["run"]: float(r["E_Eh"]) for r in csv.DictReader(open(os.path.join(S6, "d56.tsv")), delimiter="\t") if r["status"] == "measured"}
    first = {}
    for s in ("H_ts", "F_ts"):
        m = re.search(r"^FINAL SINGLE POINT ENERGY\s+(-?\d+\.\d+)", text[s] or "", re.M)
        first[s] = (float(m.group(1)) - d56e["SV_C_ctl_TS"]) if m else None
    if first["H_ts"] is not None and abs(first["H_ts"]) > GATE_D:
        stop("item D: the first energy of H_ts differs from D56's committed control at the TS by %.1e Eh (limit 1e-6)." % first["H_ts"])

    # ---- the counts (P4, P8), and gate 8 on them
    def count(s, arm):
        """a frequency step: (lines, counted values, every imaginary value, readable?)"""
        t = text[s]
        if t is None:
            return dict(ok=False, why="NOT RUN: no output")
        if "ORCA TERMINATED NORMALLY" not in t:
            return dict(ok=False, why="ORCA did not end normally")
        own = orca_list(t)
        if arm == "H":
            h = hess_file(np, os.path.join(D, s, "job.hess"))
            if h is None or len(h[1]) != NSUB:
                return dict(ok=False, why="no readable Hessian file of 24 atoms")
            w = block_wavenumbers(np, h[0], h[1], prep.MOVING)
            on = "the 63 by 63 block of the moving atoms, masses from the Hessian file, nothing projected out"
            rows_a = float(np.abs(h[0][[3 * q + c for q in prep.ANCHORS for c in range(3)], :]).max())
        else:
            if not own:
                return dict(ok=False, why="ORCA printed no list of frequencies")
            w, on, rows_a = np.array(sorted(own)), "ORCA's own list", None
        imag = [float(x) for x in w if x < 0]
        return dict(ok=True, on=on, n=len(w), imag=imag, counted=[x for x in imag if x <= -COUNTED], small=[x for x in imag if x > -COUNTED],
                    own_imag=None if own is None else sorted(x for x in own if x < 0), rows_a=rows_a,
                    central=bool(re.search(r"^Central differences\s+\.\.\.\s+used", t, re.M)), nd=num(r"^Number of displacements\s+\.\.\.\s+(\d+)", t))

    def against_record(s, c):
        r = record(os.path.join(D, s))
        if not c.get("ok") or "imaginary_counted" not in r:
            return
        theirs = [float(x) for x in r["imaginary_counted"].split()] if r["imaginary_counted"] != "none" else []
        if len(theirs) != len(c["counted"]) or any(abs(x - y) > 0.011 for x, y in zip(sorted(theirs), sorted(c["counted"]))):
            stop("%s: this reader counts %s and the in-job program recorded %s. One of the two is wrong; nothing is written until it is understood." % (
                s, " ".join("%.2f" % x for x in c["counted"]) or "none", r["imaginary_counted"]))

    def ends_against_record(arm):
        r = record(os.path.join(D, arm + "_irc"))
        e, side, how = ends.get(arm, ({}, {}, None))
        for x in ("r", "p"):
            if "%s_from" % x in r and r["%s_from" % x] != ("job_IRC_%s.xyz" % side.get(x, "?")):
                stop("%s_irc: the in-job program took %s as the %s's side; this reader takes %s." % (arm, r["%s_from" % x], "reactant" if x == "r" else "product", "job_IRC_%s.xyz" % side.get(x, "?")))

    # ---- one optimised structure by section 4
    frame = {k: a1.xyz_file(os.path.join(S6, "frame_42436", f))[1] for k, f in (("reactant", "reactant_qm.xyz"), ("ts", "transition_state_qm.xyz"), ("product", "product_qm.xyz"))}
    el = a1.xyz_file(os.path.join(S6, "frame_42436/reactant_qm.xyz"))[0]
    nm = lambda i: el[i][0] + str(i)
    bonds = [b for b in w4.BONDS if tuple(sorted(b)) not in (tuple(sorted(BRK)), tuple(sorted(FRM)))]

    def sp(folder, nel):
        r = d40.read(folder, "plain", nel, d33b)
        r["status"] = "measured" if r.get("exists") and r.get("E") is not None else ("NOT RUN" if not r.get("exists") else "NOT MEASURED")
        return r

    def points(s, arm, kind):
        o = {}
        for n in sps:
            r = sp(os.path.join(D, s, "sp_" + n), 118 if n.endswith("di") else 117)
            o[n] = r
            rows.append(dict(run="%s/sp_%s" % (s, n), arm=arm, kind="single point", status=r["status"], E_Eh="" if r.get("E") is None else "%.10f" % r["E"],
                             stability_last=(r.get("stab") or {}).get("last") or "", note="; ".join(r.get("why") or [])))
        return o

    def structure(s, arm, kind, pts, partner=None):
        """section 4 on the optimised structure of step s; kind is ts, reactant or product. Returns (word, lines, facts)"""
        d, t, held = os.path.join(D, s), text[s], arm == "H"
        rec = record(d)
        if t is None:
            rows.append(dict(run=s, arm=arm, kind=kind, status="NOT RUN"))
            return "NOT RUN", ["   NOT RUN: no output."], {}
        out_l, word, why = [], None, []
        cyc, normal, conv = t.count("GEOMETRY OPTIMIZATION CYCLE"), "ORCA TERMINATED NORMALLY" in t, "THE OPTIMIZATION HAS CONVERGED" in t
        have = os.path.isfile(os.path.join(d, "job.xyz"))
        E = re.findall(r"^FINAL SINGLE POINT ENERGY\s+(-?\d+\.\d+)", t, re.M)
        if not (cyc >= 1 and conv and normal and have):
            word = "NOT CONVERGED"
            why.append("%d cycle(s) begun; ORCA's word CONVERGED %s; normal end %s; job.xyz %s" % (cyc, "printed" if conv else "not printed", "yes" if normal else "no", "there" if have else "missing"))
        out_l.append(P("(a) ran and converged: %d cycle(s) begun; \"THE OPTIMIZATION HAS CONVERGED\" %s; ORCA ended %s." % (cyc, "printed" if conv else "NOT printed", "normally" if normal else "NOT normally"), 3))
        cart = "coordsys cartesian" in rd(os.path.join(d, "job.inp")) and "The optimization will be done in Cartesian displacement coordinates" in t
        dof = num(r"^The number of degrees of freedom\s+\.\.\.\.\s+(\d+)", t)
        fa = fixed_atoms(t)
        out_l.append(P("(b) coordinates complete, the three ways of the text: moved in Cartesians: %s; ORCA's fixed atoms 4, 15, 23 with 72 degrees of freedom: %s; the system has no charges: yes. One must hold, and the third does." % (
            "yes" if cart else "no", ("yes" if fa == list(prep.ANCHORS) and dof == 72 else "no (fixed atoms %s, degrees of freedom %s)" % ("not named" if fa is None else " ".join(map(str, fa)), dof)) if held else "not a held run"), 3))
        facts = dict(E_first=float(E[0]) if E else None, E_last=float(E[-1]) if E else None)
        if have:
            els, X1, _ = a1.xyz_file(os.path.join(d, "job.xyz"))
            _, X0, _ = a1.xyz_file(os.path.join(d, "start.xyz"))
            Xs, X0s, XF = X1[:NSUB], X0[:NSUB], frame[kind]
            br, fo, k5 = p5(Xs)
            if kind == "ts":
                out_l.append(P("(c) is not asked of a TS (R62.4). Its distances: O7-C8 %.3f A, C0-C12 %.3f A." % (br, fo), 3))
            else:
                if word is None and k5 != kind:
                    word = "REACTED" if kind == "reactant" else "NOT A PRODUCT"
                out_l.append(P("(c) it is a %s by P5's distances: O7-C8 %.3f A, C0-C12 %.3f A (%s): %s." % (
                    kind, br, fo, "at most 1.80 and at least 2.40" if kind == "reactant" else "at least 2.40 and at most 1.80", "yes" if k5 == kind else "NO"), 3))
            worst, dmax = bonds[0], 0.0
            for i, q in bonds:
                c = dist(Xs[i], Xs[q]) - dist(XF[i], XF[q])
                if abs(c) > abs(dmax):
                    dmax, worst = c, (i, q)
            near = min((dist(X1[NSUB], Xs[k]), nm(k)) for k in range(NSUB)) if len(X1) > NSUB else None
            if word is None and near is not None and near[0] < COLLAPSE:
                word = "COLLAPSED"
            if word is None and abs(dmax) > INTEGRITY:
                word = "BROKEN"
            out_l.append(P("(d) one molecule: the bond that changed most against the frame's %s is %s-%s, by %+.3f A (limit 0.15): %s. No sphere carries a charge%s." % (
                {"ts": "TS", "reactant": "R", "product": "product"}[kind], nm(worst[0]), nm(worst[1]), dmax, "BROKEN" if abs(dmax) > INTEGRITY else "whole",
                "" if near is None else "; the sphere of no charge stands %.2f A from the nearest atom (%s)" % near), 3))
            facts.update(X=Xs, br=br, fo=fo)
        else:
            out_l.append(P("(c), (d): not read, there is no last geometry.", 3))
        # (e) the legs at both levels; for a chain the TS is read with its R_IRC as D56 reads R and TS
        bound, legs = True, []
        for lv, n in (("def2-SVPD", "sv"), ("def2-TZVPD", "tz")):
            di, mo = pts[n + "_di"], pts[n + "_mo"]
            if di["status"] == "measured" and mo["status"] == "measured":
                pd, pm = (partner[n + "_di"], partner[n + "_mo"]) if partner else (None, None)
                pair = partner is not None and pd["status"] == "measured" and pm["status"] == "measured"
                _, w5 = d56.fifth_leg({"R": pd if pair else di, "TS": di}, {"R": pm if pair else mo, "TS": mo})
                v, wd = w5["TS"]
                legs.append("%s: dianion %.10f Eh, monoanion %.10f Eh, detachment energy %+.4f eV, monoanion's last analysis %s: %s%s" % (
                    lv, di["E"], mo["E"], v, mo["stab"]["last"], wd, " (read with its R_IRC)" if pair else ""))
                bound = bound and wd == "BOUND"
                facts["E_" + n] = di["E"]
            else:
                legs.append("%s: not measured (dianion %s; monoanion %s)" % (lv, di["status"], mo["status"]))
                bound = False
        if word is None and not bound:
            word = "MOVED AND NOT TRUSTED"
        out_l.append(P("(e) the control's electron binding here: " + "; ".join(legs) + ".", 3))
        word = word or "PASSED"
        out_l.append(P("WORD: %s%s" % (word, (" (" + "; ".join(why) + ")") if why else ""), 3))
        if have:
            c0, c1 = w4.centroid([list(p) for p in X0s]), w4.centroid([list(p) for p in Xs])
            ang, rmsd = w4.superpose([list(p) for p in X0s], [list(p) for p in Xs])
            out_l.append(P("printed whatever the word, from its start: the centroid moved %.3f A; rotation %.2f degrees; internal RMSD %.3f A; C0-C12 %.3f A (start %.3f); O7-C8 %.3f A (start %.3f); the dihedral O7-C8-C17-O19 %+.1f degrees (start %+.1f)." % (
                dist(c0, c1), ang, rmsd, fo, dist(X0s[FRM[0]], X0s[FRM[1]]), br, dist(X0s[BRK[0]], X0s[BRK[1]]),
                a1.dihedral(*[Xs[i] for i in DIH]), a1.dihedral(*[X0s[i] for i in DIH])), 3))
            G = a1.engrad(os.path.join(d, "job.engrad"))
            if G is not None and len(G) == NSUB:
                idx = list(prep.MOVING) if held else list(range(NSUB))
                nf, nt = a1.net(Xs, G, idx, [e[0] for e in els])
                out_l.append(P("ORCA's last gradient (job.engrad) on the %s: net force %.3f kcal/mol/A, net torque about their centre of mass %.3f kcal/mol, largest Cartesian component %.2e Eh/bohr. Beside them the committed cases of section 4 (b): at rest 0.005 to 0.217 kcal/mol/A; not at rest 13.056, 14.391 and 72.959." % (
                    "21 moving atoms" if held else "24 atoms", nf, nt, max(abs(c) for i in idx for c in G[i])), 3))
                if held:
                    facts["load"] = a1.anchors_load(np, Xs, G, prep.ANCHORS)
            else:
                out_l.append(P("ORCA's last gradient: job.engrad is not there or does not hold 24 atoms, so the net force, the torque and R62.9 are not formed for this structure.", 3))
        if E:
            out_l.append(P("its own energies: first %s Eh, last %s Eh%s." % (E[0], E[-1], "" if "E_sv" not in facts else "; the def2-SVPD single point on the last geometry less the last is %+.1e Eh" % (facts["E_sv"] - float(E[-1]))), 3))
        if rec:
            out_l.append(P("the job's own check of this step (it decides nothing here): %s%s." % (rec.get("status", "?"), (": " + rec["reason"]) if rec.get("reason") else ""), 3))
            for key, mine_v in (("xyz_sha256", sha(os.path.join(d, "job.xyz")) if have else None), ("cycles", str(cyc))):
                if key in rec and mine_v is not None and rec[key] != mine_v:
                    stop("%s: the in-job program recorded %s=%s and this reader finds %s." % (s, key, rec[key], mine_v))
        rows.append(dict(run=s, arm=arm, kind=kind, status=word, cycles=cyc, E_Eh=E[-1] if E else "", note="; ".join(why)))
        return word, out_l, facts

    # ---- the readings
    L += [P("THE GATES, as they held: the pre-registration is the committed one; the nine programs this reader uses are the committed ones; every input of d62/ is the file the committed prepare program forms from the committed files; the first part is committed and the committed cs6_d62a.py, run again, gives its last paragraph (the route is the same); every output echoes the input beside it; every link of a chain is byte for byte the file the step before it left; in the held arm no anchor and no sphere moved and ORCA's fixed atoms are 4, 15 and 23 alone; item D at the TS: the first energy of H_ts less D56's control at the TS is %s (limit 1e-6), and F_ts's is %s; the Hessian routine gives the list ORCA printed for %s to %.3f cm-1 (limit %.2f)." % (
        "not read, H_ts has no first energy yet" if first["H_ts"] is None else "%+.1e Eh" % first["H_ts"], "not read" if first["F_ts"] is None else "%+.1e Eh" % first["F_ts"], HESS_REF, hess_err, HESS_TOL)), "",
        P("READINGS OF THE TEXT MADE HERE for the control, which carries no charges; the text words them for a design. Section 4 (d) compares bonds \"with the control's structure of the same arm and kind\": for the control that is itself, so the bonds are compared with the frame-42436 structure of the same kind (R, TS, product), which is stricter. Section 4 (e): a detachment energy above zero with the monoanion's last analysis STABLE, at both levels. B is formed from the single points on the last geometries, the form both levels share; each optimisation's own last energy is printed beside it."), ""]
    loads = []
    for arm, long in (("F", "free"), ("H", "held")):
        ts, tf, irc, rr, rf, pp, r0 = (arm + x for x in ("_ts", "_tsfreq", "_irc", "_rirc", "_rircfreq", "_pirc", "_R0"))
        L += ["=" * W, "THE CONTROL'S CHAIN, %s ARM" % long.upper(), "=" * W, ""]
        pt = {s: points(s, arm, k) for s, k in ((ts, "ts"), (rr, "reactant"), (pp, "product"))}
        # R62.4
        L.append("R62.4  THE TS (%s, with the frequencies of %s)" % (ts, tf))
        w_ts, ls, f_ts = structure(ts, arm, "ts", pt[ts], partner=pt[rr])
        L += ls
        c4 = count(tf, arm)
        against_record(tf, c4)

        def said(c, want):
            if not c["ok"]:
                return ["   the count is not made: %s." % c["why"]], False
            o = [P("counted on %s: %d values. Imaginary of 20 cm-1 or more: %s. Smaller imaginary values, listed and not counted: %s.%s%s" % (
                c["on"], c["n"], " ".join("%.2f" % x for x in c["counted"]) or "none", " ".join("%.2f" % x for x in c["small"]) or "none",
                "" if arm == "F" else " ORCA's own printed list for this held run, shown and not counted: %s." % ("no list printed" if c["own_imag"] is None else " ".join("%.2f" % x for x in c["own_imag"]) or "no imaginary value"),
                "" if c["rows_a"] is None else " The anchors' rows of the Hessian file hold nothing above %.1e." % c["rows_a"]), 3),
                 P("central differences %s; displacements %s (the text: %d)." % ("used" if c["central"] else "NOT said to be used", c["nd"], 126 if arm == "H" else 144), 3)]
            if any(abs(abs(x) - COUNTED) <= HESS_TOL for x in c["imag"]):
                o.append(P("NOTE: an imaginary value lies within %.2f cm-1 of the line at 20 cm-1, which is this routine's own error against ORCA's list." % HESS_TOL, 3))
            return o, len(c["counted"]) == want
        ls, p4 = said(c4, 1)
        L += ls
        if c4["ok"]:
            L.append(P("P4 (\"exactly one imaginary mode of magnitude >= 20 cm-1\"): %s. The stricter count of STAGE6_CRITERIA (exactly one imaginary mode of any size): %d imaginary value(s), so %s. P4 governs." % (
                "PASSED" if p4 else "NOT PASSED", len(c4["imag"]), "it holds too" if len(c4["imag"]) == 1 else "it does NOT hold"), 3))
        ts_ok = w_ts == "PASSED" and p4
        L += [P("R62.4: %s" % ("PASSED" if ts_ok else "NO TS (section 4: %s; P4: %s)" % (w_ts, "passed" if p4 else "not passed" if c4["ok"] else "not counted")), 3), ""]
        rows.append(dict(run=tf, arm=arm, kind="frequencies", status="counted" if c4["ok"] else c4["why"], counted_imaginary=" ".join("%.2f" % x for x in c4.get("counted", [])) or ("none" if c4["ok"] else "")))
        # R62.5
        L.append("R62.5  THE PATH (%s; its ends minimised in %s and %s; the frequencies of %s)" % (irc, rr, pp, rf))
        e, side, how = ends.get(arm, ({}, {}, None))
        ends_against_record(arm)
        if text[irc] is None:
            L.append("   %s NOT RUN: no output." % irc)
            p5ok = False
        else:
            kinds = sorted(v[2] for v in e.values())
            p5ok = "ORCA TERMINATED NORMALLY" in text[irc] and kinds == ["product", "reactant"]
            L.append(P("P5 on the IRC's two ends: %s. ORCA ended %s. One end reactant-like and the other product-like: %s.%s" % (
                "; ".join("job_IRC_%s.xyz O7-C8 %.3f A, C0-C12 %.3f A, %s" % (k, v[0], v[1], v[2] + ("-like" if v[2] != "neither" else "")) for k, v in sorted(e.items())) or "no end file",
                "normally" if "ORCA TERMINATED NORMALLY" in text[irc] else "NOT normally", "yes, P5 PASSED" if p5ok else "NO, P5 has not passed",
                "" if p5ok or not how else " The ends were told apart for the minimisations by %s." % how), 3))
        rows.append(dict(run=irc, arm=arm, kind="irc", status="NOT RUN" if text[irc] is None else ("P5 passed" if p5ok else "P5 not passed")))
        L.append("   P6, the reactant's end minimised (%s):" % rr)
        w_r, ls, f_r = structure(rr, arm, "reactant", pt[rr], partner=None)
        L += ls
        L.append("   P6, the product's end minimised (%s):" % pp)
        w_p, ls, f_p = structure(pp, arm, "product", pt[pp], partner=None)
        L += ls
        c8 = count(rf, arm)
        against_record(rf, c8)
        L.append("   P8, the frequencies at R_IRC (%s):" % rf)
        ls, p8 = said(c8, 0)
        L += ls
        if c8["ok"]:
            L.append(P("P8 (\"a minimum has no counted imaginary mode\"): %s." % ("PASSED" if p8 else "NOT PASSED"), 3))
        rows.append(dict(run=rf, arm=arm, kind="frequencies", status="counted" if c8["ok"] else c8["why"], counted_imaginary=" ".join("%.2f" % x for x in c8.get("counted", [])) or ("none" if c8["ok"] else "")))
        path_ok = p5ok and w_r == "PASSED" and w_p == "PASSED" and p8
        L += [P("R62.5: %s" % ("PASSED" if path_ok else "NO PATH (P5: %s; P6 reactant's end: %s; P6 product's end: %s; P8: %s)" % (
            "passed" if p5ok else "not passed", w_r, w_p, "passed" if p8 else "not passed" if c8["ok"] else "not counted")), 3), ""]
        # R62.6
        L.append("R62.6  THE CONTROL'S NUMBERS, %s arm" % long)
        if ts_ok and path_ok and all(k in f_ts and k in f_r for k in ("E_sv", "E_tz")):
            B = {n: (f_ts["E_" + n] - f_r["E_" + n]) * H2K for n in ("sv", "tz")}
            L.append(P("B = E(TS) - E(R_IRC), complete by SP_PLAN's rule (the TS converged, P4, P5, R_IRC converged, P8) and with both ends passed: %.4f kcal/mol at def2-SVPD and %.4f kcal/mol at def2-TZVPD, from the single points on the last geometries of %s and %s." % (B["sv"], B["tz"], ts, rr), 3))
            if arm == "H":
                L.append(P("the text's direction, said beside every number of this arm: \"TOWARD A LOWER BARRIER than a substrate that is free, and than any softer hold. Three fixed atoms are a hold of unlimited stiffness; a scaffold gives.\"", 3))
            if f_ts.get("E_last") is not None and f_r.get("E_last") is not None:
                L.append(P("beside it, from the two optimisations' own last energies at the working level: %.4f kcal/mol." % ((f_ts["E_last"] - f_r["E_last"]) * H2K), 3))
            p0 = points(r0, arm, "reactant")
            if all(p0[n + "_di"]["status"] == "measured" for n in ("sv", "tz")):
                L.append(P("P7, reported alongside and never in place of B: R0 is %s, whose word in the first part is %s. dR0 = E(R0) - E(R_IRC): %+.4f kcal/mol at def2-SVPD, %+.4f at def2-TZVPD. E(TS) - E(R0): %.4f and %.4f kcal/mol." % (
                    r0, word_r0[r0], (p0["sv_di"]["E"] - f_r["E_sv"]) * H2K, (p0["tz_di"]["E"] - f_r["E_tz"]) * H2K, (f_ts["E_sv"] - p0["sv_di"]["E"]) * H2K, (f_ts["E_tz"] - p0["tz_di"]["E"]) * H2K), 3))
            else:
                L.append(P("P7: the single points of %s are not measured, so dR0 is not formed." % r0, 3))
            summary.append("%s arm: R62.4 PASSED, R62.5 PASSED, B = %.4f kcal/mol at def2-SVPD and %.4f at def2-TZVPD (the control in vacuo%s; not quoted as a result)." % (long.capitalize(), B["sv"], B["tz"], ", three atoms held, which the text says is toward a lower barrier than a free substrate" if arm == "H" else ""))
        else:
            L.append(P("NO B: %s." % ("; ".join(x for x in ("R62.4 is NO TS" if not ts_ok else "", "R62.5 is NO PATH" if not path_ok else "", "a single point of the TS or of R_IRC is not measured" if ts_ok and path_ok else "") if x)), 3))
            summary.append("%s arm: R62.4 %s, R62.5 %s, no B." % (long.capitalize(), "PASSED" if ts_ok else "NO TS", "PASSED" if path_ok else "NO PATH"))
        L.append("")
        if arm == "H":
            for s, f in ((ts, f_ts), (rr, f_r), (pp, f_p)):
                if "load" in f:
                    loads.append((s, f["load"]))
    L += ["=" * W, "R62.9  THE LOAD ON THE ANCHORS at the held chain's stationary structures (it decides nothing)", "=" * W, ""]
    for s, (nf, nt, tens, sides, chk) in loads:
        L.append(P("%s: net force on the three %.3f kcal/mol/A, net torque about their centroid %.3f kcal/mol (both zero for a body that nothing outside pushes); tensions %s kcal/mol/A (positive: the side would lengthen if freed). What is left after the tensions has the three's net force and torque to %.1e." % (
            s, nf, nt, "; ".join("%s-%s %+.3f" % (nm(prep.ANCHORS[i]), nm(prep.ANCHORS[q]), x) for (i, q), x in zip(sides, tens)), chk), 3))
    if not loads:
        L.append("   not formed: no held structure has a last gradient of 24 atoms.")
    L.append("")
    summary.append("R62.9: the load on the anchors is formed at %d held structure(s); it decides nothing." % len(loads))
    finish()


if __name__ == "__main__":
    main()
