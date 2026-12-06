#!/usr/bin/env python3
"""cs6_d62c_prepare.py - forms the inputs of STAGE6_DIAGNOSTIC62_NOTE3_20261204.txt (the folder d62h/) from committed
files of d62/: two re-optimisations of the held control's reactant, each started from H_rirc's last geometry moved
0.10 A (largest atom) along the one imaginary mode that H_rircfreq counted, one way and the other.

   python3 cs6_d62c_prepare.py <results repository>/phase2.2/cs_stage6 <empty output folder>
   build(S6) -> {path relative to d62h/: text}

Python 3.6, standard library, deterministic. The mode is found as the reader of round 1 counts it: the 63 by 63 block of
the moving atoms in H_rircfreq/job.hess, weighted with the masses that file carries, nothing projected out; its
eigenvectors by cyclic Jacobi rotations in plain floating point, so that every machine forms the same bytes. The
eigenvalue must give the wavenumber the in-job program recorded for H_rircfreq (-43.45 cm-1) to 0.01 cm-1, and no other
eigenvalue may be negative. The Cartesian displacement of each moving atom is its eigenvector's part over the square
root of its mass; it is scaled so that the atom that moves most moves 0.10 A. Its sign is fixed by the geometry, not by
the eigenvector routine: "p" (plus) is the direction in which C0-C12 shortens, "m" (minus) the other. The anchors (4,
15, 23) and the sphere (atom 24) are copied line for line from H_rirc/job.xyz.

Every committed file read is first checked: d62/INPUT_CHECKSUMS.sha256 for the inputs; H_rirc/job.xyz and
H_rircfreq/job.hess against the sha256 their in-job records hold; H_rircfreq/start.xyz is H_rirc/job.xyz.
"""
import hashlib, os, sys

NOTE = "STAGE6_DIAGNOSTIC62_NOTE3_20261204.txt"
DIR = "d62h"
NSUB = 24
ANCHORS = (4, 15, 23)
MOVING = tuple(i for i in range(NSUB) if i not in ANCHORS)
FRM = (0, 12)                         # C0-C12, the bond that forms
STEP = 0.10                           # A, the largest atom's move
WANT_WAVE, WAVE_TOL = -43.45, 0.01    # cm-1: H_rircfreq's record, imaginary_counted=-43.45
# hartree, bohr, atomic mass unit, speed of light (CODATA 2018), as in cs6_d62_stage.py
WAVE = (4.3597447222071e-18 / (5.29177210903e-11 ** 2 * 1.66053906660e-27)) ** 0.5 / (2.0 * 3.141592653589793 * 2.99792458e10)
W_HPC = "/home/18660916/system_development/phase2.2/cs_stage6"
SPS = ("sv_di", "sv_mo", "tz_di", "tz_mo")


def sha_b(b):
    return hashlib.sha256(b).hexdigest()


def rd(p):
    with open(p, "rb") as f:
        return f.read().decode()


def once(text, old, new, n=1):
    assert text.count(old) == n, "expected %d of %r, found %d" % (n, old, text.count(old))
    return text.replace(old, new)


def record(path):
    return dict(l.split("=", 1) for l in rd(path).split("\n") if "=" in l)


def hess(text):
    """the Hessian (Eh/bohr^2) and the masses (amu) of an ORCA Hessian file"""
    L = text.split("\n")
    i = [k for k, l in enumerate(L) if l.strip() == "$hessian"][0]
    n = int(L[i + 1].split()[0])
    H = [[None] * n for _ in range(n)]
    k = i + 2
    while True:
        cols = [int(x) for x in L[k].split()]
        k += 1
        for r in range(n):
            f = L[k].split()
            assert int(f[0]) == r and len(f) == len(cols) + 1, "the Hessian file is not in the expected form"
            for c, v in zip(cols, f[1:]):
                H[r][c] = float(v)
            k += 1
        if cols[-1] == n - 1:
            break
    assert all(v is not None for row in H for v in row), "the Hessian file is incomplete"
    j = [k for k, l in enumerate(L) if l.strip() == "$atoms"][0]
    na = int(L[j + 1].split()[0])
    M = [float(L[j + 2 + a].split()[1]) for a in range(na)]
    assert n == 3 * NSUB and na == NSUB, "the Hessian file does not hold 72 and 24"
    return H, M


def jacobi(A):
    """eigenvalues and eigenvectors (columns of V) of a symmetric matrix by cyclic Jacobi rotations, ascending"""
    n = len(A)
    A = [r[:] for r in A]
    V = [[1.0 if i == j else 0.0 for j in range(n)] for i in range(n)]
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
                for k in range(n):
                    vkp, vkq = V[k][p], V[k][q]
                    V[k][p], V[k][q] = c * vkp - s * vkq, s * vkp + c * vkq
    else:
        raise AssertionError("the Jacobi rotations did not converge")
    order = sorted(range(n), key=lambda i: A[i][i])
    return [A[i][i] for i in order], [[V[k][i] for k in range(n)] for i in order]


def xyz_lines(text):
    L = text.split("\n")
    n = int(L[0].split()[0])
    assert n == NSUB + 1 and len(L) >= 2 + n, "H_rirc/job.xyz does not hold 25 atoms"
    return L[2:2 + n]


def fmt(el, x):
    """one atom line in the layout ORCA writes its .xyz files"""
    return "  %-2s%26.14f%22.14f%22.14f" % (el, x[0], x[1], x[2])


def mode_starts(S6):
    """(the two start.xyz texts by name, facts of the mode)"""
    D = os.path.join(S6, "d62")
    xyz_t, hess_t = rd(os.path.join(D, "H_rirc", "job.xyz")), rd(os.path.join(D, "H_rircfreq", "job.hess"))
    r1, r2 = record(os.path.join(D, "H_rirc", "STAGE_RESULT.txt")), record(os.path.join(D, "H_rircfreq", "STAGE_RESULT.txt"))
    assert r1.get("status") == "PASS" and r1.get("xyz_sha256") == sha_b(xyz_t.encode()), "H_rirc/job.xyz is not the geometry its in-job record holds"
    assert r2.get("hess_sha256") == sha_b(hess_t.encode()), "H_rircfreq/job.hess is not the file its in-job record holds"
    assert rd(os.path.join(D, "H_rircfreq", "start.xyz")) == xyz_t, "H_rircfreq/start.xyz is not H_rirc/job.xyz"
    assert r2.get("imaginary_counted") == "%.2f" % WANT_WAVE, "H_rircfreq's record does not count the one imaginary mode of NOTE 3"
    lines = xyz_lines(xyz_t)
    els = [l.split()[0] for l in lines]
    X = [[float(v) for v in l.split()[1:4]] for l in lines]
    assert fmt(els[0], X[0]) == lines[0], "the atom lines of H_rirc/job.xyz are not in the layout this program writes"
    H, M = hess(hess_t)
    idx = [3 * a + c for a in MOVING for c in range(3)]
    B = [[0.5 * (H[i][j] + H[j][i]) / (M[i // 3] * M[j // 3]) ** 0.5 for j in idx] for i in idx]
    ev, vec = jacobi(B)
    wav = [(-1.0 if w < 0 else 1.0) * abs(w) ** 0.5 * WAVE for w in ev]
    assert abs(wav[0] - WANT_WAVE) <= WAVE_TOL, "the lowest wavenumber of the block is %.4f, not %.2f" % (wav[0], WANT_WAVE)
    assert wav[1] > 0, "a second eigenvalue of the block is negative"
    v = vec[0]
    d = {}
    for k, a in enumerate(MOVING):
        d[a] = [v[3 * k + c] / M[a] ** 0.5 for c in range(3)]
    big = max((sum(x * x for x in d[a]) ** 0.5, a) for a in MOVING)
    d = {a: [x * STEP / big[0] for x in d[a]] for a in MOVING}
    # the sign: plus shortens C0-C12
    u = [X[FRM[0]][c] - X[FRM[1]][c] for c in range(3)]
    r = sum(x * x for x in u) ** 0.5
    slope = sum((d.get(FRM[0], [0, 0, 0])[c] - d.get(FRM[1], [0, 0, 0])[c]) * u[c] / r for c in range(3))
    assert abs(slope) > 1e-6, "the mode does not change C0-C12 to first order; plus and minus cannot be named by it"
    if slope > 0:
        d = {a: [-x for x in d[a]] for a in MOVING}
    out, facts = {}, dict(wave=wav[0], next_wave=wav[1], biggest=big[1], el=els)
    for name, s in (("p", 1.0), ("m", -1.0)):
        Y = [x[:] for x in X]
        body = []
        for a in range(NSUB + 1):
            if a in d:
                Y[a] = [X[a][c] + s * d[a][c] for c in range(3)]
                body.append(fmt(els[a], Y[a]))
            else:
                body.append(lines[a])              # an anchor or the sphere: as ORCA wrote it
        head = "%d\nH%s_rirc start (%s): H_rirc/job.xyz moved %.2f A (largest atom) along the imaginary mode of H_rircfreq, C0-C12 %s\n" % (
            NSUB + 1, name, NOTE, STEP, "shorter" if name == "p" else "longer")
        out[name] = head + "\n".join(body) + "\n"
        facts["C0_C12_" + name] = sum((Y[FRM[0]][c] - Y[FRM[1]][c]) ** 2 for c in range(3)) ** 0.5
    facts["C0_C12"] = r
    return out, facts


def build(S6):
    D = os.path.join(S6, "d62")
    want = dict((l.split()[1], l.split()[0]) for l in rd(os.path.join(D, "INPUT_CHECKSUMS.sha256")).split("\n") if l.strip())

    def committed(rel):
        t = rd(os.path.join(D, rel))
        assert want.get(rel) == sha_b(t.encode()), "d62/%s is not the committed input (INPUT_CHECKSUMS.sha256)" % rel
        return t

    inp_min = committed("H_rirc/job.inp")
    inp_freq = committed("H_rircfreq/job.inp")
    prms = committed("H_rirc/site.ORCAFF.prms")
    assert committed("H_rircfreq/site.ORCAFF.prms") == prms
    job_hri = committed("job_HRI.pbs")
    stage2 = rd(os.path.join(D, "cs6_d62_stage2.py"))
    want2 = dict((l.split()[1], l.split()[0]) for l in rd(os.path.join(D, "INPUT_CHECKSUMS_2.sha256")).split("\n") if l.strip())
    assert want2.get("cs6_d62_stage2.py") == sha_b(stage2.encode()), "d62/cs6_d62_stage2.py is not the committed second in-job program"

    starts, facts = mode_starts(S6)
    F = {}
    F["STEPS.tsv"] = "step\tarm\tkind\tfrom\tsingle_points\tjob\n" + "".join(
        "H%s_rirc\theld\tmin\t-\tyes\tH%s\nH%s_rircfreq\theld\tfreq\tH%s_rirc\tno\tH%s\n" % (x, x.upper(), x, x, x.upper()) for x in ("p", "m"))
    tight = once(inp_min, "QMMM Opt\n", "QMMM TightOpt\n")
    for x in ("p", "m"):
        F["H%s_rirc/job.inp" % x] = tight
        F["H%s_rirc/start.xyz" % x] = starts[x]
        F["H%s_rirc/site.ORCAFF.prms" % x] = prms
        F["H%s_rircfreq/job.inp" % x] = inp_freq
        F["H%s_rircfreq/site.ORCAFF.prms" % x] = prms
    for s in SPS:
        F["sp_templates/%s.inp" % s] = committed("sp_templates/%s.inp" % s)
    F["cs6_d62_stage2.py"] = stage2
    for x in ("p", "m"):
        J = "H" + x.upper()
        t = once(job_hri, "#PBS -N cm62h_ri\n", "#PBS -N cm62r_%s\n" % x)
        t = once(t, "/d62/job_HRI.pbs.out\n", "/%s/job_%s.pbs.out\n" % (DIR, J))
        t = once(t, "# Stage 6 DIAGNOSTIC 62, round 1 (STAGE6_DIAGNOSTIC62_20261130.txt, section 3). Job HRI. Its steps, in order: H_rirc.",
                 "# Stage 6 DIAGNOSTIC 62, NOTE 3 (%s). Job %s. Its steps, in order: H%s_rirc, its four single points, H%s_rircfreq." % (NOTE, J, x, x))
        t = once(t, "W=%s/d62\n" % W_HPC, "W=%s/%s\n" % (W_HPC, DIR))
        t = once(t, ".running_HRI", ".running_%s" % J, 3)
        t = once(t, 'echo "job=HRI ', 'echo "job=%s ' % J)
        t = once(t, '"$W/cs6_d62_stage.py"', '"$W/cs6_d62_stage2.py"')
        t = once(t, 'step H_rirc\npoints H_rirc\nquit "every step of HRI passed" 0\n',
                 'step H%s_rirc\npoints H%s_rirc\nstep H%s_rircfreq\nquit "every step of %s passed" 0\n' % (x, x, x, J))
        F["job_%s.pbs" % J] = t
    F["submit.sh"] = SUBMIT % dict(note=NOTE, w=W_HPC, dir=DIR)
    F["INPUT_CHECKSUMS.sha256"] = "".join("%s  %s\n" % (sha_b(F[p].encode()), p) for p in sorted(F))
    return F


SUBMIT = """#!/bin/bash
# submit.sh - submit the two jobs of %(note)s (d62h): HP and HM, each once. Run on hpc1 by block Q4.
# Neither waits on the other. A job that has a record is never submitted again; run again after a stop, it submits only
# what has no record.
set -u
cd %(w)s/%(dir)s || { echo "STOP: %(dir)s is not on hpc1"; exit 1; }
REC=%(w)s/%(dir)s_SUBMITTED.txt
sha256sum -c --quiet INPUT_CHECKSUMS.sha256 || { echo "STOP: an input of %(dir)s on hpc1 is not the committed one."; exit 1; }
idof() { if [ -s "$REC" ]; then grep "^$1 " "$REC" | cut -d' ' -f2 | tail -n 1; fi; }
sub() {   # job
  local id
  id="$(idof "$1")"
  if [ -n "$id" ]; then echo "$1 was submitted before as $id: not submitted again"; return 0; fi
  if [ -e "job_$1.pbs.out" ] || [ -e ".running_$1" ]; then echo "STOP: $1 has a log or a lock but no record of its submission. Tell Claude."; exit 1; fi
  id="$(qsub "job_$1.pbs" 2>&1 | tail -n 1)"
  case "$id" in [0-9]*) ;; *) echo "STOP: qsub did not return a job number for $1: $id. A job submitted before it stays submitted; run this again later and it submits only the rest."; exit 1 ;; esac
  echo "$1 $id" >> "$REC" || { echo "STOP: $1 was submitted as $id but its record could not be written. Do not run this again; tell Claude."; exit 1; }
  echo "$1 submitted: $id"
}
sub HP
sub HM
echo "submitted: $(grep -c . "$REC") of 2"
"""


def main():
    if len(sys.argv) != 3:
        sys.exit("usage: python3 cs6_d62c_prepare.py <results repository>/phase2.2/cs_stage6 <empty output folder>")
    S6, out = sys.argv[1], sys.argv[2]
    if os.path.exists(out) and os.listdir(out):
        sys.exit("STOP: %s is not empty" % out)
    try:
        F = build(S6)
        _, facts = mode_starts(S6)
    except AssertionError as e:
        sys.exit("STOP: %s" % e)
    for p in sorted(F):
        q = os.path.join(out, p)
        os.makedirs(os.path.dirname(q) or ".", exist_ok=True)
        with open(q, "wb") as f:
            f.write(F[p].encode())
    print("formed %d files of %s in %s" % (len(F), DIR, out))
    print("the mode: %.4f cm-1 (the next value of the block %.2f cm-1); the atom that moves most, %.2f A: %s%d" % (
        facts["wave"], facts["next_wave"], STEP, facts["el"][facts["biggest"]], facts["biggest"]))
    print("C0-C12: H_rirc %.4f A; Hp start %.4f A; Hm start %.4f A" % (facts["C0_C12"], facts["C0_C12_p"], facts["C0_C12_m"]))
    print("INPUT_CHECKSUMS.sha256 sha256 %s" % sha_b(F["INPUT_CHECKSUMS.sha256"].encode()))


if __name__ == "__main__":
    main()
