#!/usr/bin/env python3
"""cs6_d62a.py - the reader of STAGE 6, DIAGNOSTIC 62, round 1, FIRST PART (STAGE6_DIAGNOSTIC62_20261130.txt).

The first part is 1a (the three designs at the frame's R and TS through QMMM), 1b (the frame's R carried rigidly
onto eight triangles) and the control's two reactants, free (F_R0) and held (H_R0), each with four single points.
It reads R62.1, R62.2, R62.3 for the two reactants, and R62.9 for the held one, under the text's sections 4 and 5.
The chains are read by another reader. No design is relaxed in round 1.

Committed functions it uses, each loaded by its path and each required to be the committed file:
   cs6_d62_prepare.py  build(): the inputs of d62/, formed again
   cs6_d40.py          read(): one ORCA output by its kind
   cs6_d33b.py         the stability analyses, for cs6_d40.read
   cs6_d56.py          fifth_leg(): the detachment energy and its word
   wp4_analyse.py      the bonds, the centroid and the superposition (STAGE6_CRITERIA's geometry measures)
   cs5_grid.py         load_lj(), lj_energy(): the shell's Lennard-Jones energy, as L_f42436.tsv was made

usage (as cs6_d62a_harvest.sh calls it):
   python3 cs6_d62a.py --res <results repo> --code <code repo> --prereg <pre-registration>
                       --result <result document to write> --tsv <table to write>
If a gate fails it prints why and writes nothing.
"""
import argparse, csv, hashlib, importlib.util, math, os, re, subprocess, sys, textwrap

PIN_PREREG = "c9b11ea130bff7c6c6e61def7cd0565949c604a824d6a02149d359d7e1ca532a"
S6REL = "phase2.2/cs_stage6"
DIR = "d62"
PRE = "STAGE6_DIAGNOSTIC62_20261130.txt"
USES = ("cs6_d62a.py", "cs6_d62_prepare.py", "cs6_d62_stage.py", "cs6_d40.py", "cs6_d33b.py", "cs6_d56.py", "wp4_analyse.py", "cs5_grid.py")
NSUB = 24
TARGET = {"S_n03_k1": -4.1741, "S_n06_k1": -8.1196, "S_n10_k1": -12.7315}      # R62.1: D56's ddE with the shell's term of NOTE 1, kcal/mol
ROUTE_TOL = 0.01                      # kcal/mol (R62.1)
GATE_D = 1e-6                         # Eh (section 0, item D)
R_BRK_MAX, R_FRM_MIN = 1.80, 2.40     # A, P5's distances (section 4, c)
INTEGRITY = 0.15                      # A (section 4, d; STAGE6_CRITERIA)
BRK, FRM = (7, 8), (0, 12)            # O7-C8, C0-C12
DIH = (7, 8, 17, 19)                  # O7-C8-C17-O19
# the first-order shares of section 1, item 9 (percent, n03 / n06 / n10); the other five triangles: -8 to +11
ITEM9 = {(13, 15, 17): "+96 / +128 / +113", (4, 15, 23): "-1 / +4 / +4", (4, 13, 17): "+2 / +4 / +3"}
MASS = {"C": 12.011, "H": 1.008, "O": 15.999}
BOHR = 0.529177210903
W = 100


def sha(p):
    with open(p, "rb") as f:
        return hashlib.sha256(f.read()).hexdigest()


def rd(p):
    with open(p, errors="replace", newline="") as f:
        return f.read()


def load(path, name):
    spec = importlib.util.spec_from_file_location(name, path)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def stop(why):
    print("THE READER STOPPED AT A GATE: " + why)
    print("Nothing was written.")
    sys.exit(1)


def echoed_input(text):
    """the input lines as ORCA echoes them, up to END OF INPUT"""
    out = []
    for l in text.split("\n"):
        if "****END OF INPUT****" in l:
            break
        m = re.match(r"^\|\s*\d+>( (.*))?$", l)
        if m:
            out.append((m.group(2) or "").rstrip())
    return out


def echo_ok(folder):
    """None if there is no output; True if the output echoes the job.inp beside it"""
    o = os.path.join(folder, "job.out")
    if not os.path.isfile(o):
        return None
    strip = lambda L: [x.rstrip() for x in L][:max([i + 1 for i, x in enumerate(L) if x.strip()] or [0])]
    got = echoed_input(rd(o))
    return bool(got) and strip(got) == strip(rd(os.path.join(folder, "job.inp")).split("\n"))


def xyz_file(p):
    """(elements, coordinates in A, the atom lines as they stand)"""
    L = rd(p).split("\n")
    n = int(L[0].split()[0])
    A = [l.split() for l in L[2:2 + n]]
    return [a[0] for a in A], [tuple(float(x) for x in a[1:4]) for a in A], L[2:2 + n]


def engrad(p):
    """the gradient of an ORCA .engrad file, Eh/bohr, one triple for each atom; None if unreadable"""
    try:
        L = [l.strip() for l in rd(p).split("\n") if l.strip() and not l.startswith("#")]
        n = int(L[0])
        g = [float(x) for x in L[2:2 + 3 * n]]
        return [tuple(g[3 * i:3 * i + 3]) for i in range(n)] if len(g) == 3 * n else None
    except (OSError, ValueError, IndexError):
        return None


def dist(a, b):
    return math.sqrt(sum((a[k] - b[k]) ** 2 for k in range(3)))


def cross(a, b):
    return (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])


def norm(a):
    return math.sqrt(sum(x * x for x in a))


def dihedral(p0, p1, p2, p3):
    b0 = tuple(p0[k] - p1[k] for k in range(3))
    b1 = tuple(p2[k] - p1[k] for k in range(3))
    b2 = tuple(p3[k] - p2[k] for k in range(3))
    n1 = norm(b1)
    b1 = tuple(x / n1 for x in b1)
    v = tuple(b0[k] - sum(b0[j] * b1[j] for j in range(3)) * b1[k] for k in range(3))
    w = tuple(b2[k] - sum(b2[j] * b1[j] for j in range(3)) * b1[k] for k in range(3))
    return math.degrees(math.atan2(sum(cross(b1, v)[k] * w[k] for k in range(3)), sum(v[k] * w[k] for k in range(3))))


def net(X, G, idx, el):
    """net force (kcal/mol/A) and net torque about the centre of mass of the atoms idx (kcal/mol), from a gradient in Eh/bohr"""
    k = 627.5094740631 / BOHR
    F = [tuple(-g * k for g in G[i]) for i in idx]
    m = [MASS[el[i]] for i in idx]
    com = [sum(mi * X[i][c] for mi, i in zip(m, idx)) / sum(m) for c in range(3)]
    f = [sum(x[c] for x in F) for c in range(3)]
    t = [0.0, 0.0, 0.0]
    for x, i in zip(F, idx):
        c = cross(tuple(X[i][q] - com[q] for q in range(3)), x)
        t = [t[q] + c[q] for q in range(3)]
    return norm(f), norm(t)


def anchors_load(np, X, G, anchors):
    """R62.9: the nine gradient components on the three anchors as a net force, a net torque about their centroid and three
    tensions (kcal/mol/A, kcal/mol, kcal/mol/A). A tension is the coefficient of the gradient along the gradient of a side's
    length; the three side-length gradients carry no net force and no torque, so the split is unique."""
    k = 627.5094740631 / BOHR
    r = np.array([X[i] for i in anchors])
    g = np.array([G[i] for i in anchors]) * k
    sides = [(0, 1), (0, 2), (1, 2)]
    B = np.zeros((9, 3))
    for c, (i, j) in enumerate(sides):
        u = (r[j] - r[i]) / np.linalg.norm(r[j] - r[i])
        B[3 * j:3 * j + 3, c] = u
        B[3 * i:3 * i + 3, c] = -u
    t, *_ = np.linalg.lstsq(B, g.ravel(), rcond=None)
    rest = g.ravel() - B @ t
    cen = r.mean(0)
    f = g.sum(0)
    tq = sum(np.cross(r[i] - cen, g[i]) for i in range(3))
    # what is left after the tensions must be a rigid pattern: it has the same net force and torque as the whole
    rr = rest.reshape(3, 3)
    chk = max(abs(rr.sum(0) - f).max(), abs(sum(np.cross(r[i] - cen, rr[i]) for i in range(3)) - tq).max())
    return float(np.linalg.norm(f)), float(np.linalg.norm(tq)), [float(x) for x in t], sides, float(chk)


def main():
    ap = argparse.ArgumentParser()
    for a in ("res", "code", "prereg", "result", "tsv"):
        ap.add_argument("--" + a, required=True)
    a = ap.parse_args()
    S6 = os.path.join(a.res, S6REL)
    D = os.path.join(S6, DIR)
    P2 = os.path.join(a.code, "phase2.2")

    # ---- the gates
    if not os.path.isfile(a.prereg) or sha(a.prereg) != PIN_PREREG:
        stop("the pre-registration given is not the committed %s." % PRE)
    for f in USES:
        q = subprocess.run(["git", "-C", a.code, "diff", "--quiet", "HEAD", "--", "phase2.2/" + f])
        r = subprocess.run(["git", "-C", a.code, "cat-file", "-e", "HEAD:phase2.2/" + f], stderr=subprocess.DEVNULL)
        if q.returncode or r.returncode:
            stop("%s is not committed, or differs from its committed version." % f)
    try:
        import numpy as np
    except ImportError:
        stop("numpy is not installed; cs5_grid.py and this reader need it.")
    prep, d40, d33b, d56, w4, grid = (load(os.path.join(P2, f), n) for f, n in (
        ("cs6_d62_prepare.py", "prep"), ("cs6_d40.py", "d40"), ("cs6_d33b.py", "d33b"), ("cs6_d56.py", "d56"), ("wp4_analyse.py", "w4"), ("cs5_grid.py", "grid")))
    H2K, EV = d56.H2K, d56.EV
    if cmp_bytes(os.path.join(P2, "cs6_d62_stage.py"), os.path.join(D, "cs6_d62_stage.py")) is False:
        stop("d62/cs6_d62_stage.py is not the in-job program of the code repository.")
    try:
        F = prep.build(S6)
    except AssertionError as e:
        stop("the committed prepare program does not form d62/ from the committed files: %s" % e)
    tracked = subprocess.run(["git", "-C", a.res, "ls-files", S6REL + "/" + DIR], stdout=subprocess.PIPE, check=True).stdout.decode().split("\n")
    tracked = set(os.path.relpath(t, S6REL + "/" + DIR) for t in tracked if t)
    if not set(F) <= tracked:
        stop("files of d62/ that the prepare program forms are not committed: %s" % ", ".join(sorted(set(F) - tracked)[:5]))
    for p in sorted(F):
        if rd(os.path.join(D, p)) != F[p]:
            stop("d62/%s is not the file the committed prepare program forms from the committed files." % p)
    runs = [l.split("\t") for l in F["RUNS.tsv"].split("\n")[1:] if l]
    A_runs = [r for r in runs if r[1] == "SP1"]
    B_runs = [r for r in runs if r[1] == "SP2"]
    steps = ("F_R0", "H_R0")
    sps = [n for n, _ in prep.SPS]
    for r in [x[0] for x in runs] + list(steps):
        if echo_ok(os.path.join(D, r)) is False:
            stop("%s/job.out does not echo the committed job.inp beside it." % r)
    for s in steps:
        for n in sps:
            d = os.path.join(D, s, "sp_" + n)
            if not os.path.isdir(d):
                continue
            px = os.path.join(D, s, "job.xyz")
            if not os.path.isfile(os.path.join(d, "job.inp")) or rd(os.path.join(d, "job.inp")) != F["sp_templates/%s.inp" % n]:
                stop("%s/sp_%s/job.inp is not the committed sp_templates/%s.inp." % (s, n, n))
            want = None
            if os.path.isfile(px):
                want = "%d\n%s: the 24 atoms of its last geometry (job.xyz), lines as ORCA wrote them\n" % (NSUB, s) + "".join("%s\n" % l for l in rd(px).split("\n")[2:2 + NSUB])
            if want is None or not os.path.isfile(os.path.join(d, "substrate.xyz")) or rd(os.path.join(d, "substrate.xyz")) != want:
                stop("%s/sp_%s/substrate.xyz is not the 24 atoms of %s/job.xyz." % (s, n, s))
            if echo_ok(d) is False:
                stop("%s/sp_%s/job.out does not echo its job.inp." % (s, n))
    # D56's committed energies, and the lowerings of R62.1 formed from them and from the shell
    d56e = {}
    for row in csv.DictReader(open(os.path.join(S6, "d56.tsv")), delimiter="\t"):
        if row["status"] == "measured":
            d56e[row["run"]] = float(row["E_Eh"])
    surv = {row["design"]: row for row in csv.DictReader(open(os.path.join(S6, "d56_survivors.tsv")), delimiter="\t")}
    eps, rmin = grid.load_lj(os.path.join(a.res, "05_qmmm/13_bridge/complex_solvated.ORCAFF.prms"))
    el, XR, _ = xyz_file(os.path.join(S6, "frame_42436/reactant_qm.xyz"))
    _, XT, _ = xyz_file(os.path.join(S6, "frame_42436/transition_state_qm.xyz"))
    if [x[0] for x in el] != [x[0] for x in w4.NAMES]:
        stop("the frame's atoms are not in wp4_analyse.py's order.")
    lj = lambda Q, X: float(grid.lj_energy(np.array(Q), np.array(X), eps, rmin).sum())
    nm = lambda i: el[i][0] + str(i)                       # an atom as the text names it: its element and its place from 0
    designs = [(tag, design) for tag, design, n in prep.DESIGNS]
    Q, frame = {}, {}
    for tag, design in designs:
        Q[design] = [p for _, p in prep.read_pc(rd(os.path.join(D, "B_%s_4_15_23/pc.pc" % tag)))]
        try:
            dd = ((d56e["SV_%s_di_TS" % design] - d56e["SV_C_ctl_TS"]) - (d56e["SV_%s_di_R" % design] - d56e["SV_C_ctl_R"])) * H2K
        except KeyError:
            stop("d56.tsv does not hold the measured energies of %s and the control." % design)
        sl = lj(Q[design], XT) - lj(Q[design], XR)
        frame[design] = (dd, sl)
        if abs(dd - float(surv[design]["ddE_SV_kcal"])) > 5e-5 or abs(dd + sl - TARGET[design]) > 5e-5:
            stop("D56's committed energies and the shell do not give %.4f kcal/mol for %s (formed here: %.4f + %.4f)." % (TARGET[design], design, dd, sl))
    # item D: the held control's first energy is D56's control
    gate_d = None
    oh = os.path.join(D, "H_R0", "job.out")
    if os.path.isfile(oh):
        m = re.search(r"^FINAL SINGLE POINT ENERGY\s+(-?\d+\.\d+)", rd(oh), re.M)
        if m:
            gate_d = float(m.group(1)) - d56e["SV_C_ctl_R"]
            if abs(gate_d) > GATE_D:
                stop("item D: the first energy of H_R0 differs from D56's committed control at R by %.1e Eh (limit 1e-6)." % gate_d)

    # ---- the single points
    def sp(folder, kind, nel):
        r = d40.read(folder, kind, nel, d33b)
        r["status"] = "measured" if r.get("exists") and r.get("E") is not None else ("NOT RUN" if not r.get("exists") else "NOT MEASURED")
        return r

    rows = []

    def note(r):
        return "; ".join(r.get("why") or [])

    def row(run, part, r, extra=""):
        rows.append(dict(run=run, part=part, status=r["status"], E_Eh="" if r.get("E") is None else "%.10f" % r["E"],
                         E_MM_Eh="" if r.get("e_mm") is None else "%.10f" % r["e_mm"], stability_last=(r.get("stab") or {}).get("last") or "",
                         note=(note(r) + ("; " if note(r) and extra else "") + extra)))

    P = lambda s, ind=0: "\n".join(textwrap.wrap(" ".join(s.split()), W, initial_indent=" " * ind, subsequent_indent=" " * ind, break_long_words=False))
    head = subprocess.run(["git", "-C", a.res, "rev-parse", "HEAD"], stdout=subprocess.PIPE).stdout.decode().strip()
    L = ["STAGE 6 - DIAGNOSTIC 62 - ROUND 1, FIRST PART - RESULT",
         "The route, the hold's own share, and the control's two reactants", "=" * W, ""]
    L.append(P("Read by cs6_d62a.py under %s (sections 4 and 5), which was committed with the inputs before any job was submitted. No design is relaxed in round 1. The chains are read by another reader when they have ended." % PRE))
    L.append("   results repository at %s" % head[:12])
    for f in ("cs6_d62a.py", "cs6_d62_prepare.py", "cs6_d62_stage.py"):
        L.append("   %-22s sha256 %s" % (f, sha(os.path.join(P2, f))))
    L += ["", P("THE GATES, as they held: the pre-registration is the committed one; the eight programs this reader uses are the committed ones; every input of d62/ is the file the committed prepare program forms from the committed files; every output echoes the input beside it, and each single-point folder the in-job program formed holds the committed input and the 24 atoms of its optimisation's last geometry; D56's committed energies with the shell give %s kcal/mol; item D: %s." % (
        ", ".join("%.4f" % TARGET[d] for _, d in designs),
        "H_R0 has no first energy yet, so it was not read" if gate_d is None else "the first energy of H_R0 less D56's control at R is %+.1e Eh (limit 1e-6)" % gate_d)), ""]

    # ---- R62.1
    L += ["=" * W, "R62.1  THE ROUTE (1a): the lowering through QMMM against D56's with the shell (0.01 kcal/mol)", "=" * W, ""]
    route, words = {}, []
    L.append("   design     through QMMM   D56 + shell   difference   ORCA's (MM) TS-R   the shell here   word")
    for tag, design in designs:
        rr = {st: sp(os.path.join(D, "A_%s_%s" % (tag, st)), "qmmm", 118) for st in ("R", "TS")}
        for st in rr:
            row("A_%s_%s" % (tag, st), "1a", rr[st])
        if all(rr[st]["status"] == "measured" for st in rr):
            dd = ((rr["TS"]["E"] - d56e["SV_C_ctl_TS"]) - (rr["R"]["E"] - d56e["SV_C_ctl_R"])) * H2K
            mm = (rr["TS"]["e_mm"] - rr["R"]["e_mm"]) * H2K
            ok = abs(dd - TARGET[design]) <= ROUTE_TOL
            route[design] = dd if ok else None
            w = "THE SAME" if ok else "NOT THE SAME"
            L.append("   %-10s %+10.4f    %+10.4f    %+9.4f      %+9.4f        %+9.4f      %s" % (design, dd, TARGET[design], dd - TARGET[design], mm, frame[design][1], w))
        else:
            route[design] = None
            w = "NOT MEASURED"
            L.append("   %-10s not formed: %s" % (design, "; ".join("%s %s (%s)" % (st, rr[st]["status"], note(rr[st]) or "no reason read") for st in rr if rr[st]["status"] != "measured")))
        words.append("%s %s" % (design, w))
    same = all(v is not None for v in route.values())
    measured = not any(w.endswith("NOT MEASURED") for w in words)
    L.append("")
    if same:
        L.append(P("THE ROUTE IS THE SAME for the three designs: a run through QMMM with the spheres gives D56's lowering with the shell within 0.01 kcal/mol. ORCA's (MM) difference holds the shell's change and nothing else that changes between R and TS, since the spheres do not move; the shell formed here by cs5_grid.py is beside it."))
    elif measured:
        L.append(P("THE ROUTE IS NOT THE SAME (%s). By R62.1 nothing else is read." % "; ".join(words)))
    else:
        L.append(P("THE ROUTE IS NOT SETTLED: a run of 1a is not measured (%s). R62.1 has nothing else read unless the route is the same, so nothing else is read here; a route that is not measured is not a route that differs." % "; ".join(words)))
    L.append("")

    summary = ["R62.1: " + ("THE ROUTE IS THE SAME" if same else ("THE ROUTE IS NOT THE SAME" if measured else "THE ROUTE IS NOT SETTLED")) + " (" + "; ".join(words) + ")."]
    if same:
        # ---- R62.2
        L += ["=" * W, "R62.2  THE HOLD'S OWN SHARE (1b). It decides nothing and changes no anchor.", "=" * W, ""]
        L.append(P("For a design and a triangle: ddE(frozen, held there) = [E(design) - E(control)] at the frame's TS less the same at the frame's R carried rigidly onto where the triangle's atoms stand at the TS, with the shell (cs5_grid.py's Lennard-Jones energy at both geometries). The control's energy does not change when the molecule is carried. The share is what the carrying alone takes from the frame's lowering: (ddE(frame) - ddE(held there)) / ddE(frame). Beside it, item 9's first-order share, which is first order only."))
        L.append("")
        tri_of = {}
        for r in B_runs:
            tri_of.setdefault(tuple(int(x) for x in r[5].split()), []).append(r)
        nb = 0
        for tri in prep.TRIANGLES:
            L.append("   held at %s: carry %s A; item 9's first-order share %s" % (", ".join(nm(i) for i in tri), prep.CARRY[tri],
                     (ITEM9[tri] + " %") if tri in ITEM9 else "between -8 and +11 %"))
            L.append("      design      held there   the frame's    share    the shell at the carried R / at the TS")
            for tag, design in designs:
                run = "B_%s_%d_%d_%d" % ((tag,) + tri)
                rr = sp(os.path.join(D, run), "pc", 118)
                row(run, "1b", rr)
                if rr["status"] != "measured":
                    L.append("      %-10s not formed: %s (%s)" % (design, rr["status"], note(rr) or "no reason read"))
                    continue
                _, XC, _ = xyz_file(os.path.join(D, run, "substrate.xyz"))
                e_ts = d56e["SV_%s_di_TS" % design] + lj(Q[design], XT) / H2K
                e_c = rr["E"] + lj(Q[design], XC) / H2K
                held = ((e_ts - d56e["SV_C_ctl_TS"]) - (e_c - d56e["SV_C_ctl_R"])) * H2K
                fr = TARGET[design]
                nb += 1
                L.append("      %-10s %+9.4f    %+9.4f    %+6.1f %%       %+.4f / %+.4f" % (design, held, fr, 100.0 * (fr - held) / fr, lj(Q[design], XC), lj(Q[design], XT)))
            L.append("")
        summary.append("R62.2: %d of 24 values of the hold's own share are formed; they decide nothing." % nb)

        # ---- R62.3 and R62.9
        L += ["=" * W, "R62.3  THE CONTROL'S REACTANTS (1c free, 1d held), by section 4", "=" * W, ""]
        L.append(P("Two readings of section 4 for a structure of the control, which carries no charges, said here because the text words them for a design. (d) compares bonds with the control's structure of the same arm and kind: the control is compared with the frame's R, from which it started. (e) for a structure without charges is item 13's: the detachment energy above zero with the monoanion's last analysis STABLE, at both levels; D56's four other legs compare a design with a control."))
        L.append("")
        bonds = [b for b in w4.BONDS if tuple(sorted(b)) not in (tuple(sorted(BRK)), tuple(sorted(FRM)))]
        load9 = None
        for s, arm in (("F_R0", "free"), ("H_R0", "held")):
            d = os.path.join(D, s)
            o = os.path.join(d, "job.out")
            L.append("%s, the control's reactant, %s arm" % (s, arm))
            if not os.path.isfile(o):
                L += ["   NOT RUN: no output.", ""]
                rows.append(dict(run=s, part="reactant", status="NOT RUN", E_Eh="", E_MM_Eh="", stability_last="", note=""))
                summary.append("R62.3 %s: NOT RUN." % s)
                continue
            t = rd(o)
            cyc = t.count("GEOMETRY OPTIMIZATION CYCLE")
            normal = "ORCA TERMINATED NORMALLY" in t
            conv = "THE OPTIMIZATION HAS CONVERGED" in t
            cart = "coordsys cartesian" in rd(os.path.join(d, "job.inp")) and "The optimization will be done in Cartesian displacement coordinates" in t
            E = re.findall(r"^FINAL SINGLE POINT ENERGY\s+(-?\d+\.\d+)", t, re.M)
            have = os.path.isfile(os.path.join(d, "job.xyz"))
            word, why = None, []
            if not (cyc >= 1 and conv and normal and have):
                word = "NOT CONVERGED"
                why.append("%d cycle(s) begun; ORCA's word CONVERGED %s; normal end %s; job.xyz %s" % (cyc, "printed" if conv else "not printed", "yes" if normal else "no", "there" if have else "missing"))
            L.append(P("(a) ran and converged: %d cycle(s) begun; \"THE OPTIMIZATION HAS CONVERGED\" %s; ORCA ended %s." % (cyc, "printed" if conv else "NOT printed", "normally" if normal else "NOT normally"), 3))
            L.append(P("(b) coordinates complete: %s; and the system has no charges." % ("the run moved in Cartesians (the input says so and ORCA says so)" if cart else "ORCA does not say the run moved in Cartesians"), 3))
            if have:
                els, X1, _ = xyz_file(os.path.join(d, "job.xyz"))
                _, X0, _ = xyz_file(os.path.join(d, "start.xyz"))
                Xs, X0s = X1[:NSUB], X0[:NSUB]
                br, fo = dist(Xs[BRK[0]], Xs[BRK[1]]), dist(Xs[FRM[0]], Xs[FRM[1]])
                reactant = br <= R_BRK_MAX and fo >= R_FRM_MIN
                if word is None and not reactant:
                    word = "REACTED"
                L.append(P("(c) it is a reactant by P5's distances: O7-C8 %.3f A (at most 1.80), C0-C12 %.3f A (at least 2.40): %s." % (br, fo, "yes" if reactant else "NO"), 3))
                worst, dmax = bonds[0], 0.0
                for i, j in bonds:
                    c = dist(Xs[i], Xs[j]) - dist(XR[i], XR[j])
                    if abs(c) > abs(dmax):
                        dmax, worst = c, (i, j)
                broken = abs(dmax) > INTEGRITY
                if word is None and broken:
                    word = "BROKEN"
                L.append(P("(d) one molecule: the bond that changed most against the frame's R is %s-%s, by %+.3f A (limit 0.15): %s. No sphere carries a charge%s." % (
                    nm(worst[0]), nm(worst[1]), dmax, "BROKEN" if broken else "whole",
                    "; the sphere of no charge stands %.2f A from the nearest atom (%s)" % min((dist(X1[NSUB], Xs[k]), nm(k)) for k in range(NSUB)) if len(X1) > NSUB else ""), 3))
            else:
                L.append(P("(c), (d): not read, there is no last geometry.", 3))
            # (e) the legs: the control's own electron binding at this structure, at both levels
            bound, legs = True, []
            for lv, name in (("def2-SVPD", "sv"), ("def2-TZVPD", "tz")):
                di = sp(os.path.join(d, "sp_%s_di" % name), "plain", 118)
                mo = sp(os.path.join(d, "sp_%s_mo" % name), "plain", 117)
                row("%s/sp_%s_di" % (s, name), "reactant", di)
                row("%s/sp_%s_mo" % (s, name), "reactant", mo)
                if di["status"] == "measured" and mo["status"] == "measured":
                    _, w5 = d56.fifth_leg({"R": di, "TS": di}, {"R": mo, "TS": mo})
                    v, wd = w5["R"]
                    legs.append("%s: dianion %.10f Eh, monoanion %.10f Eh, detachment energy %+.4f eV, monoanion's last analysis %s: %s" % (lv, di["E"], mo["E"], v, mo["stab"]["last"], wd))
                    bound = bound and wd == "BOUND"
                else:
                    legs.append("%s: not measured (dianion %s%s; monoanion %s%s)" % (lv, di["status"], (": " + note(di)) if note(di) else "", mo["status"], (": " + note(mo)) if note(mo) else ""))
                    bound = False
            if word is None and not bound:
                word = "MOVED AND NOT TRUSTED"
            L.append(P("(e) the control's electron binding here: " + "; ".join(legs) + ".", 3))
            if word is None:
                word = "PASSED"
            L.append("   WORD: %s%s" % (word, (" (" + "; ".join(why) + ")") if why else ""))
            if have:
                c0, c1 = w4.centroid([list(p) for p in X0s]), w4.centroid([list(p) for p in Xs])
                ang, rmsd = w4.superpose([list(p) for p in X0s], [list(p) for p in Xs])
                dh0, dh1 = dihedral(*[X0s[i] for i in DIH]), dihedral(*[Xs[i] for i in DIH])
                L.append(P("printed whatever the word, from its start (the frame's R): the centroid moved %.3f A; rotation %.2f degrees; internal RMSD %.3f A; C0-C12 %.3f A (start %.3f); O7-C8 %.3f A (start %.3f); the dihedral O7-C8-C17-O19 %+.1f degrees (start %+.1f)." % (
                    dist(c0, c1), ang, rmsd, fo, dist(X0s[FRM[0]], X0s[FRM[1]]), br, dist(X0s[BRK[0]], X0s[BRK[1]]), dh1, dh0), 3))
                G = engrad(os.path.join(d, "job.engrad"))
                if G is not None and len(G) == NSUB:
                    idx = list(range(NSUB)) if arm == "free" else list(prep.MOVING)
                    nf, nt = net(Xs, G, idx, [e[0] for e in els])
                    big = max(abs(c) for i in idx for c in G[i])
                    L.append(P("ORCA's last gradient (job.engrad) on the %s: net force %.3f kcal/mol/A, net torque about their centre of mass %.3f kcal/mol, largest Cartesian component %.2e Eh/bohr. Beside them the committed cases of section 4 (b): at rest 0.005 to 0.217 kcal/mol/A; not at rest 13.056, 14.391 and 72.959." % (
                        "24 atoms" if arm == "free" else "21 moving atoms", nf, nt, big), 3))
                    if arm == "held":
                        load9 = anchors_load(np, Xs, G, prep.ANCHORS)
                else:
                    L.append(P("ORCA's last gradient: job.engrad is missing or does not hold 24 atoms; the net force and torque are not printed.", 3))
            rows.append(dict(run=s, part="reactant", status=word, E_Eh=E[-1] if E else "", E_MM_Eh="", stability_last="", note="%d cycles" % cyc))
            summary.append("R62.3 %s: %s." % (s, word))
            L.append("")
        L += ["=" * W, "R62.9  THE LOAD ON THE ANCHORS, held arm, the control's reactant. It decides nothing.", "=" * W, ""]
        if load9 is None:
            L.append(P("Not formed: H_R0 has no last geometry or no gradient file of 24 atoms."))
            summary.append("R62.9: not formed for H_R0.")
        else:
            nf, nt, ten, sides, chk = load9
            an = prep.ANCHORS
            L.append(P("From ORCA's gradient on atoms 4, 15 and 23 at H_R0's last geometry. Its nine components split, in one way only, into a net force and a net torque about the centroid of the three, and three tensions along the sides. A tension is the derivative of the energy with the length of its side: positive where the energy rises as the side grows."))
            L.append("   net force on the three   %.3f kcal/mol/A   (zero for a control at rest)" % nf)
            L.append("   net torque               %.3f kcal/mol" % nt)
            for (i, j), tv in zip(sides, ten):
                L.append("   tension along %-8s %+.3f kcal/mol/A" % (nm(an[i]) + "-" + nm(an[j]), tv))
            L.append("   (what is left after the tensions carries the same net force and torque as the whole, to %.1e)" % chk)
            summary.append("R62.9: the load on the anchors is formed for H_R0; it decides nothing.")
        L.append("")
    else:
        for r in B_runs:
            rows.append(dict(run=r[0], part="1b", status="not read (R62.1)", E_Eh="", E_MM_Eh="", stability_last="", note=""))
        for s in steps:
            rows.append(dict(run=s, part="reactant", status="not read (R62.1)", E_Eh="", E_MM_Eh="", stability_last="", note=""))
        summary.append("R62.2, R62.3 and R62.9 are not read.")

    L += ["=" * W, "WHAT THIS IS NOT (sections 5 and 10 of the pre-registration, in short; its own words govern)", "=" * W, ""]
    L.append(P("No design is relaxed here and no barrier is formed. R62.1 is a check of the route. R62.2 decides nothing and changes no anchor. The held arm is a model beside the free one: three fixed atoms are a hold of unlimited stiffness, TOWARD A LOWER BARRIER than a free substrate. In vacuo, one frame. Nothing here is quoted as a result, and no design is kept or dropped on it (A13.4 item 5)."))
    L += ["", P(" ".join(summary))]
    txt = "\n".join(L) + "\n"
    with open(a.result, "w") as f:
        f.write(txt)
    cols = ["run", "part", "status", "E_Eh", "E_MM_Eh", "stability_last", "note"]
    with open(a.tsv, "w") as f:
        f.write("\t".join(cols) + "\n")
        for r in rows:
            f.write("\t".join(str(r[c]).replace("\t", " ") for c in cols) + "\n")
    print(txt, end="")


def cmp_bytes(p, q):
    if not os.path.isfile(p) or not os.path.isfile(q):
        return False
    return sha(p) == sha(q)


if __name__ == "__main__":
    main()
