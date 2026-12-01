#!/usr/bin/env python3
"""cs6_d62_prepare.py - form the inputs of STAGE 6, DIAGNOSTIC 62, ROUND 1 from committed files.

Round 1 of the pilot relaxation (STAGE6_DIAGNOSTIC62_20261130.txt, section 3). No design is relaxed in it.
   1a  A_<design>_<R|TS>    the three designs at the frame-42436 R and TS through QMMM with their spheres
   1b  B_<design>_<i>_<j>_<k> the frame's R carried rigidly to where three of its atoms stand at the frame's TS, for
                            eight triangles; the dianion with the design's charges, D56's committed form
   1c  F_R0                 the control's reactant, free
   1d  H_R0                 the control's reactant, held at atoms 4, 15 and 23
   1e  F_*, H_*             the control's chain in each arm: ts, tsfreq, irc, rirc, rircfreq, pirc
This program writes the inputs and the job scripts. It computes no energy and reads no output. Every geometry,
sphere, charge and protocol line is taken from a committed file; the only arithmetic is the rigid carrying of
1b, done with additions, multiplications, divisions and square roots only, so that every machine gives the same
bytes. The inputs of the steps that start from another step's output hold everything but start.xyz, which
cs6_d62_stage.py writes on hpc1 from that output.

usage:
   python3 cs6_d62_prepare.py --res <results repository> --out <folder to write d62 into>
The readers call build() and stop unless the committed d62/ is what build() gives.
"""
import argparse, hashlib, math, os, sys

S6REL = "phase2.2/cs_stage6"
DIR = "d62"
W = "/home/18660916/system_development/phase2.2/cs_stage6"
HPC = W + "/" + DIR
NSUB = 24
ANCHORS = (4, 15, 23)                                   # C4, C15, O23 (section 0, item B)
MOVING = tuple(i for i in range(NSUB) if i not in ANCHORS)
FAR = 40.0                                              # A along +x from the centroid of the frame-42436 R (item D)
WORKING = "! CAM-B3LYP D3BJ def2-SVPD def2/J RIJCOSX TightSCF"
DESIGNS = (("n03", "S_n03_k1", 3), ("n06", "S_n06_k1", 6), ("n10", "S_n10_k1", 10))
# the six triangles of item B's rule, draft 2's, and item L's
TRIANGLES = ((4, 15, 22), (4, 15, 23), (5, 15, 22), (5, 15, 23), (6, 15, 22), (6, 15, 23), (13, 15, 17), (4, 13, 17))
# the carries of the text's section 1, item 9 and section 0, item B (RMS over the 24 atoms, A), which build() must give
CARRY = {(4, 15, 22): "0.104", (4, 15, 23): "0.043", (5, 15, 22): "0.095", (5, 15, 23): "0.041", (6, 15, 22): "0.146",
         (6, 15, 23): "0.082", (13, 15, 17): "0.442", (4, 13, 17): "0.080"}
# the single points on a relaxed structure of the control: D56's committed inputs, byte for byte
SPS = (("sv_di", "SV_C_ctl_R"), ("sv_mo", "SV_C_bare_R"), ("tz_di", "TZ_C_ctl_R"), ("tz_mo", "TZ_C_bare_R"))
CAP = 3000                                              # s, for each single point of 1a and 1b
ARMS = (("F", "free"), ("H", "held"))
# step, kind, the step whose output it starts from ("-": a committed start.xyz), whether single points follow
CHAIN = (("R0", "min", "-", True), ("ts", "ts", "-", True), ("tsfreq", "freq", "ts", False), ("irc", "irc", "tsfreq", False),
         ("rirc", "min", "irc:R", True), ("rircfreq", "freq", "rirc", False), ("pirc", "min", "irc:P", True))
# job, the steps it makes, the job it waits on
JOBSTEPS = (("R0", ("R0",), "-"), ("TS", ("ts",), "-"), ("FI", ("tsfreq", "irc"), "TS"), ("RI", ("rirc",), "FI"),
            ("RF", ("rircfreq",), "RI"), ("PI", ("pirc",), "FI"))


def rd(p):
    with open(p) as f:
        return f.read()


def atom_lines(text):
    L = text.split("\n")
    assert int(L[0]) == NSUB
    A = [l for l in L[2:] if l.strip()]
    assert len(A) == NSUB
    return A


def read_pc(text):
    L = [l.split() for l in text.split("\n") if l.strip()]
    n = int(L[0][0])
    assert len(L) == n + 1 and all(len(r) == 4 for r in L[1:])
    return [(float(r[0]), (float(r[1]), float(r[2]), float(r[3]))) for r in L[1:]]


def sphere_line(p):
    return "N%17.8f%15.8f%15.8f" % p


def combined(atoms, spheres):
    n = len(spheres)
    return "%d\nsubstrate (24, QM) then %d sphere(s) (MM)\n" % (NSUB + n, n) + "".join("%s\n" % a for a in atoms) + "".join("%s\n" % sphere_line(p) for p in spheres)


def prms(template, charges):
    """the committed force-field file with its sphere rows replaced, as the committed cs6_forms2_prepare.py formed it:
    the 24 substrate rows and every other line byte for byte, one row for each sphere (the Lennard-Jones numbers are
    those of the template's first sphere row)."""
    L = template.split("\n")
    i = L.index("$atoms")
    n = int(L[i + 1].split()[0])
    rows = L[i + 2:i + 2 + n]
    assert L[i + 1].split()[1:] == ["1", "4"] and n > NSUB
    f = rows[NSUB].split()
    assert f[1] == "N"
    new = ["%6s   %-3s %12.6f %12.6f %12.6f %12.6f %12.6f" % (str(NSUB + 1 + k), "N", q, float(f[3]), float(f[4]), float(f[5]), float(f[6])) for k, q in enumerate(charges)]
    return "\n".join(L[:i + 1] + ["%d 1 4" % (NSUB + len(charges))] + rows[:NSUB] + new + L[i + 2 + n:])


def braces(idx):
    return "{" + " ".join(str(i) for i in idx) + "}"


def qmmm():
    return ("%qmmm\n  QMAtoms {0:23} end\n" + "  ActiveAtoms %s end\n  OptRegion_FixedAtoms %s end\n" % (braces(MOVING), braces(ANCHORS))
            + '  ORCAFFFilename "site.ORCAFF.prms"\nend\n')


# ---- the rigid carrying of 1b: additions, multiplications, divisions and square roots only. Python's built-in
# summation is not used on these numbers: from version 3.12 it adds floats by another rule, and the last digit differs.

def _add(values):
    s = 0.0
    for v in values:
        s = s + v
    return s


def _jacobi(A):
    """eigenvalues and eigenvectors of a small symmetric matrix by cyclic Jacobi rotations (a fixed number of sweeps)"""
    n = len(A)
    A = [r[:] for r in A]
    V = [[1.0 if i == j else 0.0 for j in range(n)] for i in range(n)]
    for _ in range(60):
        for p in range(n - 1):
            for q in range(p + 1, n):
                if abs(A[p][q]) <= 1e-300:
                    continue
                th = (A[q][q] - A[p][p]) / (2.0 * A[p][q])
                t = (1.0 if th >= 0 else -1.0) / (abs(th) + math.sqrt(th * th + 1.0))
                c = 1.0 / math.sqrt(t * t + 1.0)
                s = t * c
                for k in range(n):
                    akp, akq = A[k][p], A[k][q]
                    A[k][p], A[k][q] = c * akp - s * akq, s * akp + c * akq
                for k in range(n):
                    apk, aqk = A[p][k], A[q][k]
                    A[p][k], A[q][k] = c * apk - s * aqk, s * apk + c * aqk
                for k in range(n):
                    vkp, vkq = V[k][p], V[k][q]
                    V[k][p], V[k][q] = c * vkp - s * vkq, s * vkp + c * vkq
    return [A[i][i] for i in range(n)], V


def carry(X, Y, tri):
    """X moved as a rigid body so that its atoms tri fit, in the least-squares sense, where they stand in Y
    (Horn's closed form with a unit quaternion). Returns the moved coordinates."""
    P = [X[i] for i in tri]
    Q = [Y[i] for i in tri]
    cp = [_add(p[c] for p in P) / 3.0 for c in range(3)]
    cq = [_add(q[c] for q in Q) / 3.0 for c in range(3)]
    S = [[_add((P[k][a] - cp[a]) * (Q[k][b] - cq[b]) for k in range(3)) for b in range(3)] for a in range(3)]
    N = [[S[0][0] + S[1][1] + S[2][2], S[1][2] - S[2][1], S[2][0] - S[0][2], S[0][1] - S[1][0]],
         [S[1][2] - S[2][1], S[0][0] - S[1][1] - S[2][2], S[0][1] + S[1][0], S[2][0] + S[0][2]],
         [S[2][0] - S[0][2], S[0][1] + S[1][0], -S[0][0] + S[1][1] - S[2][2], S[1][2] + S[2][1]],
         [S[0][1] - S[1][0], S[2][0] + S[0][2], S[1][2] + S[2][1], -S[0][0] - S[1][1] + S[2][2]]]
    w, V = _jacobi(N)
    k = max(range(4), key=lambda i: w[i])
    q0, q1, q2, q3 = (V[i][k] for i in range(4))
    nrm = math.sqrt(q0 * q0 + q1 * q1 + q2 * q2 + q3 * q3)
    q0, q1, q2, q3 = q0 / nrm, q1 / nrm, q2 / nrm, q3 / nrm
    U = [[q0 * q0 + q1 * q1 - q2 * q2 - q3 * q3, 2 * (q1 * q2 - q0 * q3), 2 * (q1 * q3 + q0 * q2)],
         [2 * (q1 * q2 + q0 * q3), q0 * q0 - q1 * q1 + q2 * q2 - q3 * q3, 2 * (q2 * q3 - q0 * q1)],
         [2 * (q1 * q3 - q0 * q2), 2 * (q2 * q3 + q0 * q1), q0 * q0 - q1 * q1 - q2 * q2 + q3 * q3]]
    return [tuple(_add(U[a][b] * (x[b] - cp[b]) for b in range(3)) + cq[a] for a in range(3)) for x in X]


def rms(A, B):
    return math.sqrt(_add((a[c] - b[c]) * (a[c] - b[c]) for a, b in zip(A, B) for c in range(3)) / len(A))


def step_inp(arm, kind, r_opt, ts_opt, irc):
    """the input of a step of the chain: the committed protocol lines, the level and the file name changed, and in the
    held arm the QMMM block that FORMS TEST 2 ran"""
    common = "\n".join(r_opt[1:4]) + "\n"                              # %maxcore 3000, %pal nprocs 8 end, %scf MaxIter 250 end
    held = arm == "H"
    q = " QMMM" if held else ""
    blk = qmmm() if held else ""
    star = "* xyzfile -2 1 start.xyz\n"
    if kind == "min":                                                  # relax/S6-C R_opt: Cartesians, whole-body motion not projected
        return WORKING + q + " Opt\n" + common + "\n".join(r_opt[4:9]) + "\n" + blk + star
    if kind == "ts":                                                   # relax/S6-C TS_opt2 without NumFreq; held: Hybrid_Hess over the 21 moving atoms
        hh = "  Hybrid_Hess %s end\n" % braces(MOVING if held else range(NSUB))
        return WORKING + q + " OptTS\n" + common + "\n".join(ts_opt[4:7]) + "\n" + hh + "end\n" + blk + star
    if kind == "freq":
        return WORKING + q + " NumFreq\n" + common + blk + star
    if kind == "irc":                                                  # f42436_r6/irc/irc.inp: its %irc block as it is
        return "!" + q + WORKING[1:-len(" TightSCF")] + " IRC TightSCF\n" + common + "\n".join(irc[4:11]) + "\n" + blk + star
    raise KeyError(kind)


def build(S6, stage_text=None):
    """every file of d62/, as {relative path: text}"""
    if stage_text is None:
        stage_text = rd(os.path.join(os.path.dirname(os.path.abspath(__file__)), "cs6_d62_stage.py"))
    geo = {"R": atom_lines(rd(os.path.join(S6, "d56/SV_C_ctl_R/substrate.xyz"))), "TS": atom_lines(rd(os.path.join(S6, "d56/SV_C_ctl_TS/substrate.xyz")))}
    assert geo["R"] == atom_lines(rd(os.path.join(S6, "frame_42436/reactant_qm.xyz")))          # D56's geometries are the frame's own
    assert geo["TS"] == atom_lines(rd(os.path.join(S6, "frame_42436/transition_state_qm.xyz")))
    xyz = {st: [tuple(float(x) for x in a.split()[1:4]) for a in geo[st]] for st in geo}
    el = [a.split()[0] for a in geo["R"]]
    assert el == [a.split()[0] for a in geo["TS"]] and [el[i] for i in (0, 7, 8, 12) + ANCHORS] == ["C", "O", "C", "C", "C", "C", "O"]
    cen = [_add(r[c] for r in xyz["R"]) / NSUB for c in range(3)]
    far = (cen[0] + FAR, cen[1], cen[2])
    for st in ("R", "TS"):
        assert all(math.sqrt(_add((p[c] - far[c]) * (p[c] - far[c]) for c in range(3))) > 30.0 for p in xyz[st])
    # the sphere of no charge stands where FORMS TEST 2 ran it
    assert sphere_line(far) == rd(os.path.join(S6, "forms2/G_R/combined.xyz")).rstrip("\n").split("\n")[-1]
    # the designs' spheres and charges, from D56's committed inputs
    pc = {}
    for tag, design, n in DESIGNS:
        pr = read_pc(rd(os.path.join(S6, "d56/SV_%s_di_R/pc.pc" % design)))
        assert pr == read_pc(rd(os.path.join(S6, "d56/SV_%s_di_TS/pc.pc" % design))) and len(pr) == n and all(abs(abs(q) - 0.25) < 1e-12 for q, _ in pr)
        pc[tag] = pr
    # the force-field file: the committed one of relax/n10_A, reproduced byte for byte before any other is written
    tmpl = rd(os.path.join(S6, "relax/n10_A/R_opt/site.ORCAFF.prms"))
    L = tmpl.split("\n")
    i = L.index("$atoms")
    own = [float(r.split()[2]) for r in L[i + 2 + NSUB:i + 2 + int(L[i + 1].split()[0])]]
    assert prms(tmpl, own) == tmpl, "the builder does not reproduce the committed relax/n10_A sphere file"
    # the committed protocol lines
    r_opt = rd(os.path.join(S6, "relax/S6-C/R_opt/job.inp")).split("\n")
    ts_opt = rd(os.path.join(S6, "relax/S6-C/TS_opt2/job.inp")).split("\n")
    ctl = rd(os.path.join(S6, "d56/SV_C_ctl_R/job.inp")).split("\n")
    irc = rd(os.path.join(S6, "../../05_qmmm/24_sp_barriers/f42436_r6/irc/irc.inp")).split("\n")
    assert r_opt[0] == "! B3LYP D3BJ def2-SVP def2/J RIJCOSX TightSCF Opt" and r_opt[1:4] == ["%maxcore 3000", "%pal nprocs 8 end", "%scf MaxIter 250 end"]
    assert r_opt[4:9] == ["%geom", "  MaxIter 1000", "  coordsys cartesian", "  ProjectTR false", "end"] and r_opt[9] == "* xyzfile -2 1 combined.xyz"
    assert ts_opt[0] == "! B3LYP D3BJ def2-SVP def2/J RIJCOSX TightSCF OptTS NumFreq" and ts_opt[4:7] == ["%geom", "  MaxIter 1000", "  Calc_Hess true"]
    assert ts_opt[7] == "  Hybrid_Hess %s end" % braces(range(NSUB)) and ts_opt[8] == "end"
    assert ctl[0] == WORKING and ctl[1:7] == ["%maxcore 3000", "%pal nprocs 8 end", "%scf", "  MaxIter 300", "  STABPerform true", "end"] and ctl[7] == "* xyzfile -2 1 substrate.xyz"
    assert irc[0] == "! QMMM B3LYP D3BJ def2-SVP def2/J RIJCOSX IRC TightSCF"
    assert irc[4:11] == ["%irc", "  MaxIter 100", "  Direction both", "  InitHess read", '  Hess_Filename "freq.hess"', "  hessMode 0", "end"]

    F = {}
    runs = []
    # 1a: D56's committed control input with QMMM, the block FORMS TEST 2 ran (its G_R and G_TS), and the design's spheres
    for tag, design, n in DESIGNS:
        for st in ("R", "TS"):
            r = "A_%s_%s" % (tag, st)
            F[r + "/job.inp"] = WORKING + " QMMM\n" + "\n".join(ctl[1:7]) + "\n" + qmmm() + "* xyzfile -2 1 combined.xyz\n"
            F[r + "/combined.xyz"] = combined(geo[st], [p for _, p in pc[tag]])
            F[r + "/site.ORCAFF.prms"] = prms(tmpl, [q for q, _ in pc[tag]])
            runs.append((r, "SP1", CAP, design, st, "-", "1a: through QMMM with the design's spheres"))
    # 1b: D56's committed di input and charges, byte for byte, on the frame's R carried rigidly
    for tag, design, n in DESIGNS:
        di = rd(os.path.join(S6, "d56/SV_%s_di_R/job.inp" % design))
        assert di.split("\n")[:8] == ctl[:7] + ['%pointcharges "pc.pc"'] and di.split("\n")[8] == "* xyzfile -2 1 substrate.xyz"
        for tri in TRIANGLES:
            C = carry(xyz["R"], xyz["TS"], tri)
            assert "%.3f" % rms(C, xyz["R"]) == CARRY[tri], (tri, rms(C, xyz["R"]))
            r = "B_%s_%d_%d_%d" % ((tag,) + tri)
            F[r + "/job.inp"] = di
            F[r + "/pc.pc"] = rd(os.path.join(S6, "d56/SV_%s_di_R/pc.pc" % design))
            F[r + "/substrate.xyz"] = "%d\nframe 42436 R carried rigidly onto atoms %d, %d, %d of the frame's TS (cs6_d62_prepare.py)\n" % ((NSUB,) + tri) \
                + "".join("  %-2s %20.14f %20.14f %20.14f\n" % ((e,) + c) for e, c in zip(el, C))
            runs.append((r, "SP2", CAP, design, "R carried", "%d %d %d" % tri, "1b: D56's di form on the carried R"))
    F["RUNS.tsv"] = "run\tjob\tcap_s\tdesign\tstate\ttriangle\tform\n" + "".join("%s\t%s\t%d\t%s\t%s\t%s\t%s\n" % r for r in runs)
    # the single points that follow an optimisation of the control: D56's four committed control inputs
    for name, src in SPS:
        t = rd(os.path.join(S6, "d56/%s/job.inp" % src))
        assert t.rstrip("\n").split("\n")[-1] in ("* xyzfile -2 1 substrate.xyz", "* xyzfile -1 2 substrate.xyz")
        F["sp_templates/%s.inp" % name] = t
    # 1c, 1d, 1e: the steps
    steps = []
    for a, arm in ARMS:
        for step, kind, src, sp in CHAIN:
            s = "%s_%s" % (a, step)
            F[s + "/job.inp"] = step_inp(a, kind, r_opt, ts_opt, irc)
            if a == "H":
                F[s + "/site.ORCAFF.prms"] = prms(tmpl, [0.0])
            if src == "-":
                g = geo["R" if step == "R0" else "TS"]
                F[s + "/start.xyz"] = combined(g, [far]) if a == "H" else "%d\nframe 42436 %s, the 24 atoms as D56 has them\n" % (NSUB, "R" if step == "R0" else "TS") + "".join("%s\n" % x for x in g)
            job = a + [j for j, ss, _ in JOBSTEPS if step in ss][0]
            steps.append((s, arm, kind, "-" if src == "-" else "%s_%s" % (a, src), "yes" if sp else "no", job))
    F["STEPS.tsv"] = "step\tarm\tkind\tfrom\tsingle_points\tjob\n" + "".join("%s\t%s\t%s\t%s\t%s\t%s\n" % s for s in steps)
    F["cs6_d62_stage.py"] = stage_text
    for j in ("SP1", "SP2"):
        F["job_%s.pbs" % j] = pbs_runs(j, [r for r in runs if r[1] == j])
    for a, arm in ARMS:
        for j, ss, dep in JOBSTEPS:
            F["job_%s%s.pbs" % (a, j)] = pbs_steps(a + j, ["%s_%s" % (a, s) for s in ss], [s[0] for s in steps if s[4] == "yes"])
    F["submit.sh"] = submit()
    F["INPUT_CHECKSUMS.sha256"] = "".join("%s  %s\n" % (hashlib.sha256(F[p].encode()).hexdigest(), p) for p in sorted(F))
    return F


HEAD = """#!/bin/bash
#PBS -N %s
#PBS -l select=1:ncpus=8:mem=48gb
#PBS -l walltime=%s
#PBS -m ae
#PBS -M 18660916@sun.ac.za
#PBS -j oe
#PBS -o %s/job_%s.pbs.out
# Stage 6 DIAGNOSTIC 62, round 1 (STAGE6_DIAGNOSTIC62_20261130.txt, section 3). Job %s. %s
# No -q: the allocation is automatic. No step and no run is made twice: a folder that holds an output is left as it is.
export PATH="/apps/openmpi/4.1.1/bin:$PATH"
export LD_LIBRARY_PATH="/home/apps2/ORCA/6.0.1/lib:/apps/openmpi/4.1.1/lib:/apps/mambaforge/envs/medaka/lib:${LD_LIBRARY_PATH:-}"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
ORCA=/home/apps2/ORCA/6.0.1
W=%s
cd "$W" || exit 1
if ! mkdir .running_%s 2>/dev/null; then echo "FAIL: another job holds .running_%s in $W"; exit 1; fi
trap 'rmdir "$W/.running_%s" 2>/dev/null' EXIT
echo "job=%s host=$(hostname) start=$(date)"
echo "free memory at start:"; free -g | head -2
"""


def name(j):
    n = "cm62_" + j.lower() if j.startswith("SP") else "cm62%s_%s" % (j[0].lower(), j[1:].lower())
    assert len(n) <= 10, n                                 # a queue listing that cuts names at ten shows it whole
    return n


def pbs_runs(j, mine):
    wall = "06:00:00" if j == "SP1" else "24:00:00"
    t = HEAD % (name(j), wall, HPC, j, j, "It makes %d single points in the order below (name, cap in s); one that fails does not stop the others." % len(mine), HPC, j, j, j, j)
    t += """run() {
  d="$W/$1"
  if [ -e "$d/job.out" ]; then echo "$1 has an output already: not run again"
  else ( cd "$d" && timeout -k 10 "$2" "$ORCA/orca" job.inp > job.out 2>&1 </dev/null ); echo "$1 orca_exit=$? normal=$(grep -c 'ORCA TERMINATED NORMALLY' "$d/job.out") $(date)"; fi
}
"""
    for r in mine:
        t += "run %s %d\n" % (r[0], r[2])
    t += 'echo "end=$(date)"\n'
    t += "n=0; for r in %s; do grep -q 'ORCA TERMINATED NORMALLY' \"$W/$r/job.out\" 2>/dev/null && n=$((n+1)); done\n" % " ".join(r[0] for r in mine)
    t += 'echo "finished: $n of %d"\n' % len(mine)
    return t


def pbs_steps(j, steps, with_sp):
    t = HEAD % (name(j), "168:00:00", HPC, j, j, "Its steps, in order: %s. A step whose check fails ends the job with an error, so that no job waiting on it starts." % ", ".join(steps), HPC, j, j, j, j)
    t += """PY() { env -u LD_LIBRARY_PATH python3 "$W/cs6_d62_stage.py" "$@"; }
quit() { echo "end=$(date)"; echo "finished: $1"; exit "$2"; }
once() {   # folder: one ORCA run, never a second in the same folder
  if [ -e "$W/$1/job.out" ]; then echo "$1 has an output already: not run again"
  else ( cd "$W/$1" && "$ORCA/orca" job.inp > job.out 2>&1 </dev/null ); echo "$1 orca_exit=$? normal=$(grep -c 'ORCA TERMINATED NORMALLY' "$W/$1/job.out") $(date)"; fi
}
step() {   # folder: its start, the run, its check
  PY prep "$W" "$1" || { echo "D62_$1_FAIL at its start"; quit "FAILED at $1" 1; }
  once "$1"
  PY check "$W" "$1" || { echo "D62_$1_FAIL at its check"; quit "FAILED at $1" 1; }
  echo "D62_$1_PASS"
}
points() {   # folder of an optimisation that passed: the four single points on its last geometry; none of them stops the job
  for s in $(PY sp "$W" "$1"); do
    once "$1/$s"
    PY spcheck "$W" "$1/$s" || true
  done
}
"""
    for s in steps:
        t += "step %s\n" % s
        if s in with_sp:
            t += "points %s\n" % s
    t += 'quit "every step of %s passed" 0\n' % j
    return t


def submit():
    t = """#!/bin/bash
# submit.sh - submit the fourteen jobs of d62, round 1, each once. The chains' jobs wait on one another (afterok), as the
# SP package's submit.sh had them. Run on hpc1 by block P4. A job that has a record is never submitted again; run again
# after a stop, it submits only what has no record.
set -u
cd %s || { echo "STOP: d62 is not on hpc1"; exit 1; }
REC=%s/d62_SUBMITTED.txt
idof() { if [ -s "$REC" ]; then grep "^$1 " "$REC" | cut -d' ' -f2 | tail -n 1; fi; }
sub() {   # job, the job it waits on or -
  local id did
  id="$(idof "$1")"
  if [ -n "$id" ]; then echo "$1 was submitted before as $id: not submitted again"; return 0; fi
  if [ -e "job_$1.pbs.out" ] || [ -e ".running_$1" ]; then echo "STOP: $1 has a log or a lock but no record of its submission. Tell Claude."; exit 1; fi
  if [ "$2" = "-" ]; then id="$(qsub "job_$1.pbs" 2>&1 | tail -n 1)"
  else
    did="$(idof "$2")"
    if [ -z "$did" ]; then echo "STOP: $1 waits on $2, which has no record. Tell Claude."; exit 1; fi
    id="$(qsub -W depend=afterok:"$did" "job_$1.pbs" 2>&1 | tail -n 1)"
  fi
  case "$id" in [0-9]*) ;; *) echo "STOP: qsub did not return a job number for $1: $id. Jobs submitted before it stay submitted; run this again later and it submits only the rest."; exit 1 ;; esac
  echo "$1 $id" >> "$REC" || { echo "STOP: $1 was submitted as $id but its record could not be written. Do not run this again; tell Claude."; exit 1; }
  echo "$1 submitted: $id"
}
""" % (HPC, W)
    t += "sub SP1 -\nsub SP2 -\n"
    for a, arm in ARMS:
        for j, ss, dep in JOBSTEPS:
            t += "sub %s%s %s\n" % (a, j, "-" if dep == "-" else a + dep)
    t += 'echo "submitted: $(grep -c . "$REC") of %d"\n' % (2 + len(ARMS) * len(JOBSTEPS))
    return t


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--res", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    F = build(os.path.join(a.res, S6REL))
    dst = os.path.join(a.out, DIR)
    if os.path.exists(dst):
        sys.exit("REFUSED: %s exists already." % dst)
    for p in sorted(F):
        os.makedirs(os.path.dirname(os.path.join(dst, p)), exist_ok=True)
        with open(os.path.join(dst, p), "w", newline="") as f:
            f.write(F[p])
    print("wrote %d files into %s" % (len(F), dst))


if __name__ == "__main__":
    main()
