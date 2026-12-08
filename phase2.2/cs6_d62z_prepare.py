#!/usr/bin/env python3
"""cs6_d62z_prepare.py - forms the inputs of the folder d62z/ of STAGE 6, DIAGNOSTIC 62: the remedy of AMENDMENT 1
(A1.6, with A1.4's a and b) at the held control's R0. Two re-optimisations, each started from d62t/Ht_R0's last
geometry moved 0.10 A (largest atom) along the one imaginary mode that Ht_R0freq counted, one way and the other; each
followed by the four single points and by a frequency job. Described in STAGE6_DIAGNOSTIC62_NOTE7_20261208.txt.

   python3 cs6_d62z_prepare.py <results repository>/phase2.2/cs_stage6 <empty output folder>
   build(S6) -> {path relative to d62z/: text}

Python 3.6, standard library, deterministic. It is NOTE 3's prepare program (cs6_d62c_prepare.py) with the structure
exchanged: the routines that read the Hessian file, find the mode and write an atom line (hess, jacobi, fmt) are that
program's, text for text. The mode is found as the reader counts it: the 63 by 63 block of the moving atoms in
Ht_R0freq/job.hess, weighted with the masses that file carries, nothing projected out; its eigenvectors by cyclic
Jacobi rotations in plain floating point, so that every machine forms the same bytes. The eigenvalue must give the
wavenumber the in-job program recorded for Ht_R0freq (-25.36 cm-1) to 0.01 cm-1, and no other eigenvalue may be
negative. The Cartesian displacement of each moving atom is its eigenvector's part over the square root of its mass; it
is scaled so that the atom that moves most moves 0.10 A. Its sign is fixed by the geometry, not by the eigenvector
routine: "p" (plus) is the direction in which C0-C12 shortens, "m" (minus) the other (A1.4, a). The anchors (4, 15, 23)
and the sphere (atom 24) are copied line for line from Ht_R0/job.xyz.

Nothing else is changed: the optimisation's input is Ht_R0's committed one, byte for byte (ORCA's TightOpt thresholds,
A1.2); the frequency job's is Ht_R0freq's; the single points' are d62t's; the job script is d62t's job_HRT.pbs with the
job's name, log, folder and steps exchanged; the in-job program is d62t's cs6_d62_stage3.py.

Every committed file read is first checked: the two lists of d62t against the sha256 pinned here; the inputs against
d62t/INPUT_CHECKSUMS.sha256; Ht_R0/job.xyz and Ht_R0freq/job.hess against d62t/OUTPUTS.sha256 and against the sha256
their in-job records hold; Ht_R0freq/start.xyz is Ht_R0/job.xyz.
"""
import hashlib, os, sys

NOTE = "STAGE6_DIAGNOSTIC62_NOTE7_20261208.txt"
DIR = "d62z"
SRC = "d62t"
END, FREQ = "Ht_R0", "Ht_R0freq"
PIN_IN = "76abf977e3a71e43811042647ca135e40e6d91258764c2a29f85d0080f59086f"        # d62t/INPUT_CHECKSUMS.sha256, as committed
PIN_OUT = "62b0d413de27cbc85f0e3e92d2ead2b5e81e31a261bd66bbf02c13b21e7c31d1"       # d62t/OUTPUTS.sha256, as committed
STAGE3 = "cs6_d62_stage3.py"
NSUB = 24
ANCHORS = (4, 15, 23)
MOVING = tuple(i for i in range(NSUB) if i not in ANCHORS)
FRM = (0, 12)                         # C0-C12, the bond that forms
STEP = 0.10                           # A, the largest atom's move
WANT_WAVE, WAVE_TOL = -25.36, 0.01    # cm-1: Ht_R0freq's record, imaginary_counted=-25.36
# hartree, bohr, atomic mass unit, speed of light (CODATA 2018), as in cs6_d62_stage.py
WAVE = (4.3597447222071e-18 / (5.29177210903e-11 ** 2 * 1.66053906660e-27)) ** 0.5 / (2.0 * 3.141592653589793 * 2.99792458e10)
W_HPC = "/home/18660916/system_development/phase2.2/cs_stage6"
SPS = ("sv_di", "sv_mo", "tz_di", "tz_mo")
JOBS = (("p", "ZP"), ("m", "ZM"))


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


def fmt(el, x):
    """one atom line in the layout ORCA writes its .xyz files"""
    return "  %-2s%26.14f%22.14f%22.14f" % (el, x[0], x[1], x[2])

def sums(path):
    return dict((l.split()[1], l.split()[0]) for l in rd(path).split("\n") if l.strip())


def xyz_lines(text):
    L = text.split("\n")
    n = int(L[0].split()[0])
    assert n == NSUB + 1 and len(L) >= 2 + n, "%s/job.xyz does not hold 25 atoms" % END
    return L[2:2 + n]


def mode_starts(S6):
    """(the two start.xyz texts by name, facts of the mode)"""
    D = os.path.join(S6, SRC)
    assert sha_b(rd(os.path.join(D, "OUTPUTS.sha256")).encode()) == PIN_OUT, "%s/OUTPUTS.sha256 is not the committed list this program was written for" % SRC
    outs = sums(os.path.join(D, "OUTPUTS.sha256"))
    xyz_t, hess_t = rd(os.path.join(D, END, "job.xyz")), rd(os.path.join(D, FREQ, "job.hess"))
    assert outs.get(END + "/job.xyz") == sha_b(xyz_t.encode()), "%s/job.xyz is not the collected output (OUTPUTS.sha256)" % END
    assert outs.get(FREQ + "/job.hess") == sha_b(hess_t.encode()), "%s/job.hess is not the collected output (OUTPUTS.sha256)" % FREQ
    r1, r2 = record(os.path.join(D, END, "STAGE_RESULT.txt")), record(os.path.join(D, FREQ, "STAGE_RESULT.txt"))
    assert r1.get("status") == "PASS" and r1.get("xyz_sha256") == sha_b(xyz_t.encode()), "%s/job.xyz is not the geometry its in-job record holds" % END
    assert r2.get("hess_sha256") == sha_b(hess_t.encode()), "%s/job.hess is not the file its in-job record holds" % FREQ
    assert rd(os.path.join(D, FREQ, "start.xyz")) == xyz_t, "%s/start.xyz is not %s/job.xyz" % (FREQ, END)
    assert r2.get("imaginary_counted") == "%.2f" % WANT_WAVE, "%s's record does not count the one imaginary value of NOTE 7" % FREQ
    lines = xyz_lines(xyz_t)
    els = [l.split()[0] for l in lines]
    X = [[float(v) for v in l.split()[1:4]] for l in lines]
    assert fmt(els[0], X[0]) == lines[0], "the atom lines of %s/job.xyz are not in the layout this program writes" % END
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
    facts["moves"] = sorted(((sum(x * x for x in d[a]) ** 0.5, a) for a in MOVING), reverse=True)
    for name, s in (("p", 1.0), ("m", -1.0)):
        Y = [x[:] for x in X]
        body = []
        for a in range(NSUB + 1):
            if a in d:
                Y[a] = [X[a][c] + s * d[a][c] for c in range(3)]
                body.append(fmt(els[a], Y[a]))
            else:
                body.append(lines[a])              # an anchor or the sphere: as ORCA wrote it
        head = "%d\nHt%s_R0 start (%s): %s/%s/job.xyz moved %.2f A (largest atom) along the imaginary mode of %s, C0-C12 %s\n" % (
            NSUB + 1, name, NOTE, SRC, END, STEP, FREQ, "shorter" if name == "p" else "longer")
        out[name] = head + "\n".join(body) + "\n"
        facts["C0_C12_" + name] = sum((Y[FRM[0]][c] - Y[FRM[1]][c]) ** 2 for c in range(3)) ** 0.5
    facts["C0_C12"] = r
    return out, facts


def build(S6):
    D = os.path.join(S6, SRC)
    assert sha_b(rd(os.path.join(D, "INPUT_CHECKSUMS.sha256")).encode()) == PIN_IN, "%s/INPUT_CHECKSUMS.sha256 is not the committed list this program was written for" % SRC
    want = sums(os.path.join(D, "INPUT_CHECKSUMS.sha256"))

    def committed(rel):
        t = rd(os.path.join(D, rel))
        assert want.get(rel) == sha_b(t.encode()), "%s/%s is not the committed input (INPUT_CHECKSUMS.sha256)" % (SRC, rel)
        return t

    inp_min = committed(END + "/job.inp")
    assert "QMMM TightOpt\n" in inp_min and "OptRegion_FixedAtoms {4 15 23} end" in inp_min, "%s's input is not a held optimisation at TightOpt" % END
    inp_freq = committed(FREQ + "/job.inp")
    prms = committed(END + "/site.ORCAFF.prms")
    assert committed(FREQ + "/site.ORCAFF.prms") == prms
    job_hrt = committed("job_HRT.pbs")
    stage3 = committed(STAGE3)

    starts, facts = mode_starts(S6)
    F = {}
    F["STEPS.tsv"] = "step\tarm\tkind\tfrom\tsingle_points\tjob\n" + "".join(
        "Ht%s_R0\theld\tmin\t-\tyes\t%s\nHt%s_R0freq\theld\tfreq\tHt%s_R0\tno\t%s\n" % (x, J, x, x, J) for x, J in JOBS)
    for x, J in JOBS:
        F["Ht%s_R0/job.inp" % x] = inp_min
        F["Ht%s_R0/start.xyz" % x] = starts[x]
        F["Ht%s_R0/site.ORCAFF.prms" % x] = prms
        F["Ht%s_R0freq/job.inp" % x] = inp_freq
        F["Ht%s_R0freq/site.ORCAFF.prms" % x] = prms
    for s in SPS:
        F["sp_templates/%s.inp" % s] = committed("sp_templates/%s.inp" % s)
    F[STAGE3] = stage3
    for x, J in JOBS:
        t = once(job_hrt, "#PBS -N cm62t_r0\n", "#PBS -N cm62z_%s\n" % x)
        t = once(t, "/%s/job_HRT.pbs.out\n" % SRC, "/%s/job_%s.pbs.out\n" % (DIR, J))
        t = once(t, "# Stage 6 DIAGNOSTIC 62, AMENDMENT 1 (STAGE6_DIAGNOSTIC62_AMENDMENT1_20261207.txt, A1.3). Job HRT. Its steps, in order: Ht_R0, its four single points, Ht_R0freq.",
                 "# Stage 6 DIAGNOSTIC 62, AMENDMENT 1's remedy at the held control's R0 (A1.6 and A1.4; %s). Job %s. Its steps, in order: Ht%s_R0, its four single points, Ht%s_R0freq." % (NOTE, J, x, x))
        t = once(t, "W=%s/%s\n" % (W_HPC, SRC), "W=%s/%s\n" % (W_HPC, DIR))
        t = once(t, ".running_HRT", ".running_%s" % J, 3)
        t = once(t, 'echo "job=HRT ', 'echo "job=%s ' % J)
        t = once(t, 'step Ht_R0\npoints Ht_R0\nstep Ht_R0freq\nquit "every step of HRT passed" 0\n',
                 'step Ht%s_R0\npoints Ht%s_R0\nstep Ht%s_R0freq\nquit "every step of %s passed" 0\n' % (x, x, x, J))
        assert "HRT" not in t and "d62t" not in t and "cm62t" not in t and '"$W/%s"' % STAGE3 in t
        F["job_%s.pbs" % J] = t
    F["submit.sh"] = SUBMIT % dict(note=NOTE, w=W_HPC, dir=DIR)
    F["INPUT_CHECKSUMS.sha256"] = "".join("%s  %s\n" % (sha_b(F[p].encode()), p) for p in sorted(F))
    return F


SUBMIT = """#!/bin/bash
# submit.sh - submit the two jobs of %(note)s (%(dir)s): ZP and ZM, each once. Run on hpc1 by block Z4.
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
sub ZP
sub ZM
echo "submitted: $(grep -c . "$REC") of 2"
"""


def main():
    if len(sys.argv) != 3:
        sys.exit("usage: python3 cs6_d62z_prepare.py <results repository>/phase2.2/cs_stage6 <empty output folder>")
    S6, out = sys.argv[1], sys.argv[2]
    if os.path.exists(out) and os.listdir(out):
        sys.exit("STOP: %s is not empty" % out)
    try:
        F = build(S6)
        _, facts = mode_starts(S6)
    except (AssertionError, OSError) as e:
        sys.exit("STOP: %s" % e)
    for p in sorted(F):
        q = os.path.join(out, p)
        os.makedirs(os.path.dirname(q) or ".", exist_ok=True)
        with open(q, "wb") as f:
            f.write(F[p].encode())
    print("formed %d files of %s in %s" % (len(F), DIR, out))
    print("the mode: %.4f cm-1 (the next value of the block %.2f cm-1); the atom that moves most, %.2f A: %s%d" % (
        facts["wave"], facts["next_wave"], STEP, facts["el"][facts["biggest"]], facts["biggest"]))
    print("the atoms that move 0.02 A or more in it: " + ", ".join("%s%d %.3f" % (facts["el"][a], a, m) for m, a in facts["moves"] if m >= 0.02))
    print("C0-C12: %s %.4f A; Htp start %.4f A; Htm start %.4f A" % (END, facts["C0_C12"], facts["C0_C12_p"], facts["C0_C12_m"]))
    print("INPUT_CHECKSUMS.sha256 sha256 %s" % sha_b(F["INPUT_CHECKSUMS.sha256"].encode()))


if __name__ == "__main__":
    main()
