#!/usr/bin/env python3
"""cs6_d62_stage4.py - the in-job steps of STAGE 6, DIAGNOSTIC 62, FOURTH VERSION, for the steps of a DESIGN (rounds 2
and 3; STAGE6_DIAGNOSTIC62_NOTE5_20261207.txt). It is cs6_d62_stage3.py with these changes and no other:

 1. A STEP MAY BELONG TO A DESIGN. STEPS.tsv has a seventh column, design: "-" for the control, else the design's tag,
    and the folder holds charges/<tag>.pc, D56's committed file of that design's charges and places. A design's step
    carries that many spheres after the 24 atoms; the control's carries one in the held arm (of no charge) and none
    in the free arm. The number of atoms a step must hold follows from this, where the third version had 25 and 24.
 2. NO SPHERE MOVES, IN EITHER ARM. The third version looked at the anchors and the one sphere of the held arm. Here
    every sphere of the step is looked at, and in the free arm too (there the spheres are the only atoms that stand
    still); the anchors as before, in the held arm only.
 3. THE FREE ARM OF A DESIGN RUNS THROUGH QMMM, and ORCA may by its own distance rule take a sphere into its optimiser
    as a fixed atom (the committed relax/n10_A did: "Fixed atoms used in optimizer ... 33"). What ORCA printed is
    recorded for a free step and is not a condition: the run moves in Cartesians, where a fixed atom has no freedom.
    The held arm's conditions are as they were (4, 15 and 23 alone; a region of 24).
 4. THE SINGLE POINTS OF A DESIGN are six: the dianion and the monoanion with the charges and the dianion without
    them, at both levels (the text, section 2), each with D56's committed input; the two with charges get pc.pc, a
    copy of charges/<tag>.pc. The control's are the four they were.
 5. WHAT A STEP SHOULD BE is read from the last part of its name (R0, rirc, pirc), so that a design's tag can stand in
    the middle (H_n03_R0).

What follows is the third version's own description; it holds here with those changes.

cs6_d62_stage3.py - the in-job steps of STAGE 6, DIAGNOSTIC 62, THIRD VERSION, for what runs under
STAGE6_DIAGNOSTIC62_AMENDMENT1_20261207.txt. It is the committed cs6_d62_stage2.py with two changes and no other:

 1. THE COUNT OF IMAGINARY VALUES HAS NO TOLERANCE (A1.1). After a ts exactly one imaginary value, after a minimum
    none, of any size. The second version counted only values of 20 cm-1 or more and listed smaller ones; here every
    imaginary value is counted, and the record's key imaginary_below_20 is gone. Where the count is made is as it was
    (held: the 63 by 63 block of the moving atoms; free: ORCA's own list).
 2. EVERY OPTIMISATION MUST HAVE RUN WITH ORCA'S TIGHTOPT THRESHOLDS (A1.2). A min or a ts step fails unless the
    "Convergence Tolerances" ORCA printed are TolE 1e-6 Eh, TolMAXG 1e-4 and TolRMSG 3e-5 Eh/bohr, TolMAXD 1e-3 and
    TolRMSD 6e-4 bohr, and a ts step also unless ORCA printed "Following TS mode number" (it searched for a saddle).
    The thresholds are recorded.

What follows is the second version's own description; it holds here with those two changes ("20 cm-1 or more" in its
text is now "of any size").

cs6_d62_stage2.py - the in-job steps of STAGE 6, DIAGNOSTIC 62, round 1, SECOND VERSION, for the continuation of the free
chain under STAGE6_DIAGNOSTIC62_NOTE2_20261202.txt. It is the committed cs6_d62_stage.py with two changes and no other:

 1. THE CHECK OF A FREE FREQUENCY STEP. The first version asked ORCA's output for the line "Number of displaced atoms
    ... 24". ORCA prints that line only where a list of atoms was given (the held arm's QMMM job prints it, with 21); a
    plain frequency job prints none, and the first version stopped the free chain at F_tsfreq on 2 December 2026 over
    its absence, though ORCA had ended normally with central differences and 144 displacements. Here a free step is
    asked for 144 displacements, and for 24 displaced atoms only where ORCA prints such a line. The held check is as
    it was (21 and 126).
 2. A STEP'S SECOND RECORD. A step that already has a STAGE_RESULT.txt keeps it untouched; its new record is written
    to STAGE_RESULT_2.txt, once. A step's record is read from STAGE_RESULT_2.txt where there is one, else from
    STAGE_RESULT.txt. So the first record of F_tsfreq stays as the first version wrote it.

What follows is the first version's own description; it holds here unchanged.

cs6_d62_stage.py - the in-job steps of STAGE 6, DIAGNOSTIC 62, round 1 (STAGE6_DIAGNOSTIC62_20261130.txt, section 3).

Called by the job scripts on hpc1 before and after each ORCA run, as the SP package's sp_stage.py was. Python 3.6,
standard library, deterministic. It forms no protocol line: every job.inp is a committed file, and this program
writes only start.xyz (and copies a Hessian file) from the output of the step before. Every check writes
<step>/STAGE_RESULT.txt (key=value lines; status=PASS or FAIL) and exits 1 on FAIL, so that the job stops and no
job that waits on it starts. Its words decide only whether a job goes on. NO READING IS TAKEN FROM THEM: the
committed readers read every number anew from the outputs.

   prep W STEP      before a step. A step that starts from a committed start.xyz: the committed files are there
                    (INPUT_CHECKSUMS.sha256). A frequency step: the last geometry of the optimisation before it. The
                    IRC: the geometry of the TS's frequencies and their Hessian file. An end: the end of the IRC that
                    check recorded for it. The step it starts from must have passed.
   check W STEP     after the run.
                    every kind: ORCA ended normally.
                    min, ts:  "THE OPTIMIZATION HAS CONVERGED"; the last geometry holds the start's atoms; in the held
                              arm ORCA's "Fixed atoms used in optimizer" names 4, 15 and 23 and no other, its region
                              for the optimiser is 24, its degrees of freedom are 72 in internal coordinates (ts) or
                              63 in Cartesians (min), and no anchor and no sphere has moved (1e-6 A); for a ts the
                              Hessian at its start counts 63 displacements held, 72 free; an R0 or a reactant end is
                              reactant-like and a product end product-like by P5's distances.
                    freq:     central differences; 21 displaced atoms held, 24 free; 126 displacements held, 144 free;
                              job.hess with 72 and 24; counted imaginary modes (20 cm-1 or more): exactly one after a
                              ts, none after a minimum. Held: counted on the 63 by 63 block of the moving atoms,
                              mass-weighted, nothing projected out. Free: counted on ORCA's own list.
                    irc:      both end files hold the start's atoms; held: no anchor and no sphere moved. The ends
                              are told apart by P5's distances; where an end has not reached them, the end with the
                              shorter O7-C8 is the reactant's side, if it also has the longer C0-C12. Writes
                              r_start.xyz and p_start.xyz, copies of those ends.
   sp W STEP        after an optimisation that passed: the four single-point folders on its last geometry (the 24
                    atoms), each with a committed input of sp_templates/. Prints their names.
   spcheck W PATH   after a single point: ended normally and printed an energy. Never stops a job.
Reactant-like: O7-C8 <= 1.80 A and C0-C12 >= 2.40 A. Product-like: C0-C12 <= 1.80 A and O7-C8 >= 2.40 A.
"""
import hashlib, os, re, shutil, sys

NSUB = 24
ANCHORS = (4, 15, 23)
MOVING = tuple(i for i in range(NSUB) if i not in ANCHORS)
BRK, FRM = (7, 8), (0, 12)            # O7-C8 breaks, C0-C12 forms (0-based, as in ORCA)
R_BRK_MAX, R_FRM_MIN = 1.80, 2.40     # A, P5's distances
TIGHT = (("TolE", 1.0e-6), ("TolMAXG", 1.0e-4), ("TolRMSG", 3.0e-5), ("TolMAXD", 1.0e-3), ("TolRMSD", 6.0e-4))   # ORCA's TightOpt
MOVE_TOL = 1e-6                       # A
SPS = ("sv_di", "sv_mo", "tz_di", "tz_mo")                       # the control: D56's ctl and bare forms
SPS_DESIGN = ("sv_di", "sv_mo", "sv_ctl", "tz_di", "tz_mo", "tz_ctl")  # a design: D56's di and mo forms with pc.pc, and its ctl form
CHARGED = ("sv_di", "sv_mo", "tz_di", "tz_mo")
# hartree, bohr, atomic mass unit, speed of light (CODATA 2018): sqrt(Eh / (bohr^2 amu)) / (2 pi c), in cm-1
WAVE = (4.3597447222071e-18 / (5.29177210903e-11 ** 2 * 1.66053906660e-27)) ** 0.5 / (2.0 * 3.141592653589793 * 2.99792458e10)


def sha(p):
    with open(p, "rb") as f:
        return hashlib.sha256(f.read()).hexdigest()


def result(W, step, status, items, reason=""):
    L = ["step=%s" % step, "status=%s" % status] + (["reason=%s" % reason] if reason else []) + ["%s=%s" % kv for kv in items]
    name = "STAGE_RESULT.txt"
    if os.path.isfile(os.path.join(W, step, name)):
        name = "STAGE_RESULT_2.txt"          # the step has a first record: it is left as it is
        if os.path.isfile(os.path.join(W, step, name)):
            print("%s: it has a second record already; no third is written" % step, file=sys.stderr)
            sys.exit(1)
    with open(os.path.join(W, step, name), "w") as f:
        f.write("\n".join(L) + "\n")
    print("%s: %s%s (record: %s)" % (step, status, (" - " + reason) if reason else "", name), file=sys.stderr)
    for kv in items:
        print("   %s=%s" % kv, file=sys.stderr)
    sys.exit(0 if status == "PASS" else 1)


def fail(W, step, reason, items=()):
    result(W, step, "FAIL", list(items), reason)


def read_result(W, step):
    p = os.path.join(W, step, "STAGE_RESULT_2.txt")
    if not os.path.isfile(p):
        p = os.path.join(W, step, "STAGE_RESULT.txt")
    if not os.path.isfile(p):
        return {}
    return dict(l.rstrip("\n").split("=", 1) for l in open(p) if "=" in l)


def steps(W):
    L = [l.rstrip("\n").split("\t") for l in open(os.path.join(W, "STEPS.tsv")) if l.strip()]
    assert L[0] == ["step", "arm", "kind", "from", "single_points", "job", "design"]
    return dict((r[0], r[1:]) for r in L[1:])


def spheres(W, arm, design):
    """the number of spheres a step carries after its 24 atoms"""
    if design == "-":
        return 1 if arm == "held" else 0
    L = [l for l in open(os.path.join(W, "charges", design + ".pc")).read().split("\n") if l.strip()]
    n = int(L[0].split()[0])
    assert n >= 1 and len(L) == n + 1
    return n


def committed(W):
    return dict((l.split()[1], l.split()[0]) for l in open(os.path.join(W, "INPUT_CHECKSUMS.sha256")) if l.strip())


def read_xyz(p, nat):
    """the atoms of an xyz file as (element, x, y, z) strings; None unless it holds nat atoms"""
    if not os.path.isfile(p):
        return None
    L = open(p).read().split("\n")
    try:
        n = int(L[0].split()[0])
    except (ValueError, IndexError):
        return None
    R = [l.split()[:4] for l in L[2:2 + n]]
    if n != nat or len(R) != nat or any(len(r) < 4 for r in R):
        return None
    return R


def fl(r):
    return (float(r[1]), float(r[2]), float(r[3]))


def dist(a, b):
    return ((a[0] - b[0]) ** 2 + (a[1] - b[1]) ** 2 + (a[2] - b[2]) ** 2) ** 0.5


def rc(R):
    return dist(fl(R[BRK[0]]), fl(R[BRK[1]])), dist(fl(R[FRM[0]]), fl(R[FRM[1]]))


def kind_of(b, f):
    if b <= R_BRK_MAX and f >= R_FRM_MIN:
        return "reactant"
    if f <= R_BRK_MAX and b >= R_FRM_MIN:
        return "product"
    return "neither"


def same_elements(R, S):
    return all(a[0].lower() == b[0].lower() for a, b in zip(R, S))


def still_move(R, S, held):
    """the largest move, between two geometries, of an atom that must stand still: every sphere, and in the held arm
    the anchors, A; 0.0 where there is none (the free control)"""
    idx = (ANCHORS if held else ()) + tuple(range(NSUB, len(R)))
    return max([dist(fl(R[i]), fl(S[i])) for i in idx] or [0.0])


def run_seconds(t):
    m = re.search(r"TOTAL RUN TIME: (\d+) days (\d+) hours (\d+) minutes (\d+) seconds", t)
    return "" if not m else str(((int(m.group(1)) * 24 + int(m.group(2))) * 60 + int(m.group(3))) * 60 + int(m.group(4)))


def energies(t):
    return re.findall(r"^FINAL SINGLE POINT ENERGY(?: \(QM/MM\))?\s+(-?\d+\.\d+)", t, re.M)


def tolerances(t):
    """the convergence tolerances of the optimiser as ORCA printed them: name -> value"""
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


def num(pattern, t):
    m = re.search(pattern, t, re.M)
    return int(m.group(1)) if m else None


def fixed_atoms(t):
    """the atoms ORCA names after 'Fixed atoms used in optimizer', over as many lines as it uses; None if the line is absent"""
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


def output(W, step):
    p = os.path.join(W, step, "job.out")
    if not os.path.isfile(p):
        fail(W, step, "no job.out (ORCA did not start)")
    return open(p, errors="replace").read()


def hess_file(p):
    """the matrix and the masses of an ORCA Hessian file, and the sizes after $hessian and $atoms; None if unreadable"""
    try:
        L = open(p).read().split("\n")
        i = [k for k, l in enumerate(L) if l.strip() == "$hessian"][0]
        n = int(L[i + 1].split()[0])
        H = [[None] * n for _ in range(n)]
        k = i + 2
        while True:
            cols = [int(x) for x in L[k].split()]
            k += 1
            for r in range(n):
                f = L[k].split()
                if int(f[0]) != r or len(f) != len(cols) + 1:
                    return None
                for c, v in zip(cols, f[1:]):
                    H[r][c] = float(v)
                k += 1
            if cols[-1] == n - 1:
                break
        if any(v is None for row in H for v in row):
            return None
        j = [k for k, l in enumerate(L) if l.strip() == "$atoms"][0]
        na = int(L[j + 1].split()[0])
        M = [float(L[j + 2 + a].split()[1]) for a in range(na)]
        return H, M, n, na
    except (ValueError, IndexError, OSError):
        return None


def eigenvalues(A):
    """the eigenvalues of a symmetric matrix by cyclic Jacobi rotations, ascending"""
    n = len(A)
    A = [r[:] for r in A]
    scale = sum(A[i][i] * A[i][i] for i in range(n)) + 2.0 * sum(A[p][q] * A[p][q] for p in range(n) for q in range(p + 1, n))
    for _ in range(100):
        off = sum(A[p][q] * A[p][q] for p in range(n) for q in range(p + 1, n))
        if off <= 1e-26 * scale:
            break
        for p in range(n - 1):
            for q in range(p + 1, n):
                if abs(A[p][q]) <= 1e-300:
                    continue
                th = (A[q][q] - A[p][p]) / (2.0 * A[p][q])
                t = (1.0 if th >= 0 else -1.0) / (abs(th) + (th * th + 1.0) ** 0.5)
                c = 1.0 / (t * t + 1.0) ** 0.5
                s = t * c
                for k in range(n):
                    akp, akq = A[k][p], A[k][q]
                    A[k][p], A[k][q] = c * akp - s * akq, s * akp + c * akq
                Ap, Aq = A[p], A[q]
                for k in range(n):
                    apk, aqk = Ap[k], Aq[k]
                    Ap[k], Aq[k] = c * apk - s * aqk, s * apk + c * aqk
    return sorted(A[i][i] for i in range(n))


def block_wavenumbers(H, M):
    """the wavenumbers of the moving atoms' own Hessian: the 63 by 63 block, mass-weighted, nothing projected out;
    an imaginary one is given as a negative number, as ORCA prints it"""
    idx = [3 * a + c for a in MOVING for c in range(3)]
    B = [[0.5 * (H[i][j] + H[j][i]) / (M[i // 3] * M[j // 3]) ** 0.5 for j in idx] for i in idx]
    return [(-1.0 if w < 0 else 1.0) * abs(w) ** 0.5 * WAVE for w in eigenvalues(B)]


def orca_wavenumbers(t):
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


def prep(W, step):
    S = steps(W)
    if step not in S:
        fail(W, step, "unknown step")
    arm, kind, src, sp, job, design = S[step]
    d = os.path.join(W, step)
    st = os.path.join(d, "start.xyz")
    want = committed(W)
    if design != "-":
        p = os.path.join(W, "charges", design + ".pc")
        if not os.path.isfile(p) or sha(p) != want.get("charges/%s.pc" % design):
            fail(W, step, "charges/%s.pc is missing or is not the committed file (INPUT_CHECKSUMS.sha256)" % design)
    for f in ("job.inp",) + (("site.ORCAFF.prms",) if arm == "held" or design != "-" else ()) + (("start.xyz",) if src == "-" else ()):
        p = os.path.join(d, f)
        if not os.path.isfile(p) or sha(p) != want.get("%s/%s" % (step, f)):
            fail(W, step, "%s is missing or is not the committed file (INPUT_CHECKSUMS.sha256)" % f)
    if src == "-":
        print("%s: the committed inputs are in place" % step, file=sys.stderr)
        return

    def put(source, target, recorded):
        if not os.path.isfile(source) or (recorded is not None and sha(source) != recorded):
            fail(W, step, "%s is missing or is not the file its check recorded" % os.path.relpath(source, W))
        if os.path.exists(target):
            if sha(target) != sha(source):
                fail(W, step, "%s exists already and is not %s" % (os.path.relpath(target, W), os.path.relpath(source, W)))
        else:
            shutil.copyfile(source, target)

    base, _, end = src.partition(":")
    r = read_result(W, base)
    if r.get("status") != "PASS":
        fail(W, step, "%s has not passed its check" % base)
    if kind == "freq":
        put(os.path.join(W, base, "job.xyz"), st, r.get("xyz_sha256"))
    elif kind == "irc":
        put(os.path.join(W, base, "start.xyz"), st, r.get("start_sha256"))
        put(os.path.join(W, base, "job.hess"), os.path.join(d, "freq.hess"), r.get("hess_sha256"))
    elif kind == "min" and end in ("R", "P"):
        f = "%s_start.xyz" % end.lower()
        put(os.path.join(W, base, f), st, r.get("%s_start_sha256" % end.lower()))
    else:
        fail(W, step, "STEPS.tsv gives this step no start this program knows")
    print("%s: start.xyz is in place (sha256 %s)" % (step, sha(st)), file=sys.stderr)


def check(W, step):
    S = steps(W)
    if step not in S:
        fail(W, step, "unknown step")
    arm, kind, src, sp, job, design = S[step]
    held = arm == "held"
    nat = NSUB + spheres(W, arm, design)
    d = os.path.join(W, step)
    t = output(W, step)
    it = [("run_seconds", run_seconds(t))]
    if "ORCA TERMINATED NORMALLY" not in t:
        fail(W, step, "ORCA did not end normally", it)
    start = read_xyz(os.path.join(d, "start.xyz"), nat)
    if start is None:
        fail(W, step, "start.xyz does not hold %d atoms" % nat, it)
    it.append(("start_sha256", sha(os.path.join(d, "start.xyz"))))

    if kind in ("min", "ts"):
        it.append(("cycles", str(t.count("GEOMETRY OPTIMIZATION CYCLE"))))
        if "THE OPTIMIZATION HAS CONVERGED" not in t:
            fail(W, step, "the optimisation did not converge", it)
        tol = tolerances(t)
        it.append(("tolerances", " ".join("%s %.1e" % (n, tol[n]) for n, _ in TIGHT if n in tol) or "not printed"))
        if any(n not in tol or abs(tol[n] - v) > 1e-12 for n, v in TIGHT):
            fail(W, step, "ORCA's convergence tolerances are not TightOpt's (AMENDMENT 1, A1.2)", it)
        if kind == "ts" and not re.search(r"^Following TS mode number", t, re.M):
            fail(W, step, "ORCA did not print that it followed a TS mode: this was not a search for a saddle", it)
        px = os.path.join(d, "job.xyz")
        R = read_xyz(px, nat)
        if R is None or not same_elements(R, start):
            fail(W, step, "job.xyz does not hold the start's %d atoms" % nat, it)
        internal = kind == "ts"
        dof = num(r"^The number of degrees of freedom\s+\.\.\.\.\s+(\d+)", t) if internal else num(r"^Number of degrees of freedom\s+\.\.\.\.\s+(\d+)", t)
        it.append(("degrees_of_freedom", str(dof)))
        if held or nat > NSUB:
            fa = fixed_atoms(t)
            reg = num(r"^Size of region for optimizer\s+\.\.\.\s+(\d+)", t)
            mv = still_move(R, start, held)
            it += [("fixed_atoms_in_optimizer", " ".join(str(x) for x in fa) if fa is not None else "no such line"), ("region_for_optimizer", str(reg)),
                   ("spheres", str(nat - NSUB)), ("anchors_and_spheres_max_move_A" if held else "spheres_max_move_A", "%.1e" % mv)]
            if held and fa != list(ANCHORS):
                fail(W, step, "ORCA's fixed atoms in the optimiser are not 4, 15 and 23 alone", it)
            if held and reg != NSUB:
                fail(W, step, "ORCA's region for the optimiser is not the 24 atoms", it)
            if held and dof != (72 if internal else 63):
                fail(W, step, "ORCA's count of degrees of freedom is not %d" % (72 if internal else 63), it)
            if mv > MOVE_TOL:
                fail(W, step, "an anchor or a sphere moved" if held else "a sphere moved", it)
        if kind == "ts":
            nd = num(r"^Number of displacements\s+\.\.\.\s+(\d+)", t)
            it.append(("displacements_of_starting_hessian", str(nd)))
            if nd != (63 if held else 72):
                fail(W, step, "the Hessian at the start does not count %d displacements" % (63 if held else 72), it)
        br, fo = rc(R)
        k = kind_of(br, fo)
        E = energies(t)
        it += [("O7_C8_A", "%.3f" % br), ("C0_C12_A", "%.3f" % fo), ("substrate", k), ("energy_Eh", E[-1] if E else ""), ("xyz_sha256", sha(px))]
        want = {"R0": "reactant", "rirc": "reactant", "pirc": "product"}.get(step.rsplit("_", 1)[1])
        if want and k != want:
            fail(W, step, "the optimised substrate is %s, expected %s" % (k, want), it)
        result(W, step, "PASS", it)

    if kind == "freq":
        cd = re.findall(r"^Central differences\s+\.\.\.\s+(.+?)\s*$", t, re.M)
        na = num(r"^Number of displaced atoms\s+\.\.\.\s+(\d+)", t)
        nd = num(r"^Number of displacements\s+\.\.\.\s+(\d+)", t)
        it += [("central_differences", "; ".join(cd) or "no such line"), ("displaced_atoms", str(na)), ("displacements", str(nd))]
        if cd != ["used"]:
            fail(W, step, "not one line 'Central differences' saying 'used'", it)
        if held and (na != 21 or nd != 126):
            fail(W, step, "not 21 displaced atoms and 126 displacements", it)
        if not held and (nd != 144 or na not in (None, 24)):
            fail(W, step, "not 144 displacements, or a line of displaced atoms that does not say 24", it)
        ph = os.path.join(d, "job.hess")
        hf = hess_file(ph) if os.path.isfile(ph) else None
        if hf is None:
            fail(W, step, "no job.hess, or it could not be read", it)
        H, M, n, natoms = hf
        it += [("hess_size", str(n)), ("hess_atoms", str(natoms)), ("hess_sha256", sha(ph))]
        if n != 3 * NSUB or natoms != NSUB:
            fail(W, step, "job.hess does not hold 72 and 24", it)
        own = orca_wavenumbers(t)
        if own is None and not held:
            fail(W, step, "no VIBRATIONAL FREQUENCIES block", it)
        if held:
            F = block_wavenumbers(H, M)
            it.append(("counted_on", "the 63 by 63 block of the moving atoms, nothing projected out"))
            it.append(("orca_list_imaginary_not_counted", "no list printed" if own is None else (" ".join("%.2f" % v for v in sorted(own) if v < 0) or "none")))
        else:
            F = own
            it.append(("counted_on", "ORCA's own list"))
        cnt = sorted(v for v in F if v < 0)
        it += [("modes", str(len(F))), ("count", "every imaginary value, no tolerance (AMENDMENT 1, A1.1)"),
               ("imaginary_counted", " ".join("%.2f" % v for v in cnt) or "none"),
               ("lowest_real_cm-1", "%.2f" % min([v for v in F if v > 0] or [0.0]))]
        want = 1 if S[src][1] == "ts" else 0
        if len(cnt) != want:
            fail(W, step, "%d imaginary value(s), expected %d" % (len(cnt), want), it)
        result(W, step, "PASS", it)

    if kind == "irc":
        ends = {}
        for e in ("F", "B"):
            p = os.path.join(d, "job_IRC_%s.xyz" % e)
            R = read_xyz(p, nat)
            if R is None or not same_elements(R, start):
                fail(W, step, "job_IRC_%s.xyz is missing or does not hold the start's %d atoms" % (e, nat), it)
            if held or nat > NSUB:
                mv = still_move(R, start, held)
                it.append(("end_%s_anchors_and_spheres_max_move_A" % e, "%.1e" % mv))
                if mv > MOVE_TOL:
                    fail(W, step, "an anchor or a sphere moved in job_IRC_%s.xyz" % e, it)
            br, fo = rc(R)
            ends[e] = (kind_of(br, fo), br, fo, p)
            it.append(("end_%s" % e, "%s O7-C8 %.3f C0-C12 %.3f" % (ends[e][0], br, fo)))
        kinds = sorted(v[0] for v in ends.values())
        if kinds == ["product", "reactant"]:
            side = dict((e, "r" if v[0] == "reactant" else "p") for e, v in ends.items())
            it.append(("ends_told_apart_by", "P5's distances"))
        else:
            f, b = ends["F"], ends["B"]
            if f[1] < b[1] and f[2] > b[2]:
                side = {"F": "r", "B": "p"}
            elif b[1] < f[1] and b[2] > f[2]:
                side = {"F": "p", "B": "r"}
            else:
                fail(W, step, "the two ends of the IRC cannot be told apart: neither has both the shorter O7-C8 and the longer C0-C12", it)
            it.append(("ends_told_apart_by", "the shorter O7-C8 and the longer C0-C12; P5's distances are not reached at both ends"))
        for e in ("F", "B"):
            dst = os.path.join(d, "%s_start.xyz" % side[e])
            shutil.copyfile(ends[e][3], dst)
            it += [("%s_from" % side[e], "job_IRC_%s.xyz" % e), ("%s_start_sha256" % side[e], sha(dst))]
        result(W, step, "PASS", it)

    fail(W, step, "STEPS.tsv gives this step a kind this program does not know", it)


def sp(W, step):
    S = steps(W)
    if step not in S or S[step][3] != "yes":
        print("%s: no single points belong to this step" % step, file=sys.stderr)
        sys.exit(1)
    arm, design = S[step][0], S[step][5]
    r = read_result(W, step)
    px = os.path.join(W, step, "job.xyz")
    if r.get("status") != "PASS" or not os.path.isfile(px) or sha(px) != r.get("xyz_sha256"):
        print("%s: it has not passed, or job.xyz is not the geometry its check recorded" % step, file=sys.stderr)
        sys.exit(1)
    R = read_xyz(px, NSUB + spheres(W, arm, design))
    pcp = os.path.join(W, "charges", design + ".pc")
    L = open(px).read().split("\n")
    geo = "%d\n%s: the 24 atoms of its last geometry (job.xyz), lines as ORCA wrote them\n" % (NSUB, step) + "".join("%s\n" % l for l in L[2:2 + NSUB])
    want = committed(W)
    names = []
    if design != "-" and (not os.path.isfile(pcp) or sha(pcp) != want.get("charges/%s.pc" % design)):
        print("%s: charges/%s.pc is not the committed file" % (step, design), file=sys.stderr)
        sys.exit(1)
    for s in (SPS if design == "-" else SPS_DESIGN):
        tn = s if design == "-" else ("q_" + s if s in CHARGED else s)       # a design's charged forms are sp_templates/q_<name>.inp
        tp = os.path.join(W, "sp_templates", tn + ".inp")
        if R is None or not os.path.isfile(tp) or sha(tp) != want.get("sp_templates/%s.inp" % tn):
            print("%s: sp_templates/%s.inp is not the committed file, or job.xyz is unreadable" % (step, tn), file=sys.stderr)
            sys.exit(1)
        d = os.path.join(W, step, "sp_" + s)
        os.makedirs(d, exist_ok=True)
        files = [("job.inp", open(tp).read()), ("substrate.xyz", geo)]
        if design != "-" and s in CHARGED:
            files.append(("pc.pc", open(pcp).read()))
        for f, text in files:
            p = os.path.join(d, f)
            if os.path.exists(p):
                if open(p).read() != text:
                    print("%s/sp_%s/%s exists already and is not what belongs there" % (step, s, f), file=sys.stderr)
                    sys.exit(1)
            else:
                with open(p, "w") as fh:
                    fh.write(text)
        names.append("sp_" + s)
    print(" ".join(names))


def spcheck(W, path):
    p = os.path.join(W, path, "job.out")
    t = open(p, errors="replace").read() if os.path.isfile(p) else ""
    E = energies(t)
    ok = "ORCA TERMINATED NORMALLY" in t and bool(E)
    with open(os.path.join(W, path, "STAGE_RESULT.txt"), "w") as f:
        f.write("step=%s\nstatus=%s\nenergy_Eh=%s\nrun_seconds=%s\n" % (path, "PASS" if ok else "FAIL", E[-1] if E else "", run_seconds(t)))
    print("%s: %s" % (path, "PASS" if ok else "FAIL (it does not stop the job)"), file=sys.stderr)


if __name__ == "__main__":
    a = sys.argv[1:]
    if len(a) == 3 and a[0] in ("prep", "check", "sp", "spcheck"):
        {"prep": prep, "check": check, "sp": sp, "spcheck": spcheck}[a[0]](a[1], a[2])
    else:
        sys.exit("usage: cs6_d62_stage4.py <prep|check|sp|spcheck> <the folder on hpc1> <step>")
