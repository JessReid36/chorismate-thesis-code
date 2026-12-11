#!/usr/bin/env python3
"""cs6_d62m_prepare.py - forms the inputs of the folder d62m/ of STAGE 6, DIAGNOSTIC 62: the remedy of AMENDMENT 1
(A1.4, a and b) at the reactant end of S_n03_k1's held chain, which round 3, part 2b, read NOT A MINIMUM by A1.1. Two
re-optimisations, each started from d62k/H_n03_rirc's last geometry with its 21 moving atoms moved along the one
imaginary mode that H_n03_rircfreq counted, scaled so that the atom that moves most moves 0.10 A, one way and the
other; each followed by the six single points of a design and by a frequency job. Described in
STAGE6_DIAGNOSTIC62_NOTE10_20261211.txt.

   python3 cs6_d62m_prepare.py <results repository>/phase2.2/cs_stage6 <empty output folder>
   build(S6) -> {path relative to d62m/: text}

Python 3.6, standard library, deterministic. It is NOTE 7's prepare program (cs6_d62z_prepare.py) with the structure
exchanged: the routines that read the Hessian file, find the mode and write an atom line (hess, jacobi, fmt) are that
program's, text for text. The mode is found as the reader counts it: the 63 by 63 block of the moving atoms in
H_n03_rircfreq/job.hess, weighted with the masses that file carries, nothing projected out; its eigenvectors by cyclic
Jacobi rotations in plain floating point, so that every machine forms the same bytes. The eigenvalue must give the
wavenumber the in-job program recorded for H_n03_rircfreq (-51.84 cm-1) to 0.01 cm-1, and no other eigenvalue may be
negative, so that "the imaginary mode of largest magnitude in the counted list" (A1.4, a) is that one. The Cartesian
displacement of each moving atom is its eigenvector's part over the square root of its mass; it is scaled so that the
atom that moves most moves 0.10 A. Its sign is fixed by the geometry, not by the eigenvector routine: "p" (plus) is
the direction in which C0-C12 shortens, "m" (minus) the other (A1.4, a). The anchors (4, 15, 23) and the three spheres
(atoms 24, 25, 26) are copied line for line from H_n03_rirc/job.xyz.

Nothing else is changed ("Everything else as the end", A1.4, a): the optimisation's input is H_n03_rirc's committed
one, byte for byte (ORCA's TightOpt thresholds, A1.2; Cartesians; the hold at 4, 15 and 23); the frequency job's is
H_n03_rircfreq's; the single points' are d62k's six; the charges are d62k's charges/n03.pc; the job script is d62k's
job_KR03.pbs with the job's name, log, folder and steps exchanged and the frequency step added after the single
points; the in-job program is d62k's cs6_d62_stage4.py, which names what a step should be from the last part of its
name, so the two re-optimisations are Hp_n03_rirc and Hm_n03_rirc.

Every committed file read is first checked: the two lists of d62k against the sha256 pinned here; the inputs against
d62k/INPUT_CHECKSUMS.sha256; H_n03_rirc/job.xyz and H_n03_rircfreq/job.hess against d62k/OUTPUTS.sha256 and against
the sha256 their in-job records hold; H_n03_rircfreq/start.xyz is H_n03_rirc/job.xyz. It stops unless the committed
result of round 3, part 2b, is the one pinned here and reads S_n03_k1's R_IRC NOT A MINIMUM with A1.4's remedy to
follow.
"""
import hashlib, os, sys

NOTE = "STAGE6_DIAGNOSTIC62_NOTE10_20261211.txt"
DIR = "d62m"
SRC = "d62k"
TAG, DESIGN = "n03", "S_n03_k1"
END, FREQ = "H_n03_rirc", "H_n03_rircfreq"
PIN_IN = "7c7071ce91dfdbf4949c3441b796fe35666742bcafefe8757cd6018d5ad7b4e5"        # d62k/INPUT_CHECKSUMS.sha256, as committed
PIN_OUT = "72179567f05124424f1fd331223c522315f8827d60579be3466e53fb0fcc518a"       # d62k/OUTPUTS.sha256, as committed
RESULT = "STAGE6_DIAGNOSTIC62_ROUND3_2B_RESULT_20261211.txt"
PIN_RESULT = "f3bd2bd81aebb806ba8e6d648611182b39ecc9f921b5bb76f51c0928a7f60de3"    # the committed result of round 3, part 2b
SAYS = "S_n03_k1: R62.4 PASSED; R62.5 R_IRC NOT A MINIMUM, A1.4's remedy follows; no B."
STAGE4 = "cs6_d62_stage4.py"
MODEL_JOB = "job_KR03.pbs"
NSUB = 24
NSPH = 3
ANCHORS = (4, 15, 23)
MOVING = tuple(i for i in range(NSUB) if i not in ANCHORS)
FRM = (0, 12)                         # C0-C12, the bond that forms
STEP = 0.10                           # A, the largest atom's move
WANT_WAVE, WAVE_TOL = -51.84, 0.01    # cm-1: H_n03_rircfreq's record, imaginary_counted=-51.84
# hartree, bohr, atomic mass unit, speed of light (CODATA 2018), as in cs6_d62_stage.py
WAVE = (4.3597447222071e-18 / (5.29177210903e-11 ** 2 * 1.66053906660e-27)) ** 0.5 / (2.0 * 3.141592653589793 * 2.99792458e10)
W_HPC = "/home/18660916/system_development/phase2.2/cs_stage6"
SPS = ("q_sv_di", "q_sv_mo", "q_tz_di", "q_tz_mo", "sv_ctl", "tz_ctl")
JOBS = (("p", "MP03"), ("m", "MM03"))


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
    assert n == NSUB + NSPH and len(L) >= 2 + n, "%s/job.xyz does not hold %d atoms" % (END, NSUB + NSPH)
    return L[2:2 + n]


def mode_starts(S6):
    """(the two start.xyz texts by name, facts of the mode)"""
    D = os.path.join(S6, SRC)
    res = rd(os.path.join(S6, RESULT))
    assert sha_b(res.encode()) == PIN_RESULT, "%s is not the committed result this program was written for" % RESULT
    assert " ".join(res.split()).count(SAYS) == 1, "%s does not read S_n03_k1's R_IRC NOT A MINIMUM with A1.4's remedy to follow" % RESULT
    assert sha_b(rd(os.path.join(D, "OUTPUTS.sha256")).encode()) == PIN_OUT, "%s/OUTPUTS.sha256 is not the committed list this program was written for" % SRC
    outs = sums(os.path.join(D, "OUTPUTS.sha256"))
    xyz_t, hess_t = rd(os.path.join(D, END, "job.xyz")), rd(os.path.join(D, FREQ, "job.hess"))
    assert outs.get(END + "/job.xyz") == sha_b(xyz_t.encode()), "%s/job.xyz is not the collected output (OUTPUTS.sha256)" % END
    assert outs.get(FREQ + "/job.hess") == sha_b(hess_t.encode()), "%s/job.hess is not the collected output (OUTPUTS.sha256)" % FREQ
    r1, r2 = record(os.path.join(D, END, "STAGE_RESULT.txt")), record(os.path.join(D, FREQ, "STAGE_RESULT.txt"))
    assert r1.get("status") == "PASS" and r1.get("xyz_sha256") == sha_b(xyz_t.encode()), "%s/job.xyz is not the geometry its in-job record holds" % END
    assert r2.get("hess_sha256") == sha_b(hess_t.encode()), "%s/job.hess is not the file its in-job record holds" % FREQ
    assert rd(os.path.join(D, FREQ, "start.xyz")) == xyz_t, "%s/start.xyz is not %s/job.xyz" % (FREQ, END)
    assert r2.get("imaginary_counted") == "%.2f" % WANT_WAVE, "%s's record does not count the one imaginary value of the result" % FREQ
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
    out, facts = {}, dict(wave=wav[0], next_wave=wav[1], biggest=big[1], el=els, slope=-abs(slope))
    facts["moves"] = sorted(((sum(x * x for x in d[a]) ** 0.5, a) for a in MOVING), reverse=True)
    for name, s in (("p", 1.0), ("m", -1.0)):
        Y = [x[:] for x in X]
        body = []
        for a in range(NSUB + NSPH):
            if a in d:
                Y[a] = [X[a][c] + s * d[a][c] for c in range(3)]
                body.append(fmt(els[a], Y[a]))
            else:
                body.append(lines[a])              # an anchor or a sphere: as ORCA wrote it
        head = "%d\nH%s_%s_rirc start (%s): %s/%s/job.xyz moved %.2f A (largest atom) along the imaginary mode of %s, C0-C12 %s\n" % (
            NSUB + NSPH, name, TAG, NOTE, SRC, END, STEP, FREQ, "shorter" if name == "p" else "longer")
        out[name] = head + "\n".join(body) + "\n"
        facts["C0_C12_" + name] = sum((Y[FRM[0]][c] - Y[FRM[1]][c]) ** 2 for c in range(3)) ** 0.5
        facts["O7_C8_" + name] = sum((Y[7][c] - Y[8][c]) ** 2 for c in range(3)) ** 0.5
    facts["C0_C12"] = r
    facts["O7_C8"] = sum((X[7][c] - X[8][c]) ** 2 for c in range(3)) ** 0.5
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
    assert "QMMM TightOpt\n" in inp_min and "coordsys cartesian" in inp_min and "OptRegion_FixedAtoms {4 15 23} end" in inp_min, "%s's input is not a held optimisation in Cartesians at TightOpt" % END
    inp_freq = committed(FREQ + "/job.inp")
    prms = committed(END + "/site.ORCAFF.prms")
    assert committed(FREQ + "/site.ORCAFF.prms") == prms
    pc = committed("charges/%s.pc" % TAG)
    assert int(pc.split("\n")[0].split()[0]) == NSPH, "charges/%s.pc does not hold %d charges" % (TAG, NSPH)
    model = committed(MODEL_JOB)
    stage4 = committed(STAGE4)

    starts, facts = mode_starts(S6)
    F = {}
    F["STEPS.tsv"] = "step\tarm\tkind\tfrom\tsingle_points\tjob\tdesign\n" + "".join(
        "H%s_%s_rirc\theld\tmin\t-\tyes\t%s\t%s\nH%s_%s_rircfreq\theld\tfreq\tH%s_%s_rirc\tno\t%s\t%s\n" % (x, TAG, J, TAG, x, TAG, x, TAG, J, TAG) for x, J in JOBS)
    for x, J in JOBS:
        F["H%s_%s_rirc/job.inp" % (x, TAG)] = inp_min
        F["H%s_%s_rirc/start.xyz" % (x, TAG)] = starts[x]
        F["H%s_%s_rirc/site.ORCAFF.prms" % (x, TAG)] = prms
        F["H%s_%s_rircfreq/job.inp" % (x, TAG)] = inp_freq
        F["H%s_%s_rircfreq/site.ORCAFF.prms" % (x, TAG)] = prms
    for s in SPS:
        F["sp_templates/%s.inp" % s] = committed("sp_templates/%s.inp" % s)
    F["charges/%s.pc" % TAG] = pc
    F[STAGE4] = stage4
    for x, J in JOBS:
        t = once(model, "#PBS -N cm62k_r03\n", "#PBS -N cm62m_%s03\n" % x)
        t = once(t, "/%s/job_KR03.pbs.out\n" % SRC, "/%s/job_%s.pbs.out\n" % (DIR, J))
        t = once(t, "# Stage 6 DIAGNOSTIC 62, round 3 (STAGE6_DIAGNOSTIC62_20261130.txt, section 3, 2b; STAGE6_DIAGNOSTIC62_NOTE9_20261209.txt). Job KR03. Its steps, in order: H_n03_rirc and its six single points.",
                 "# Stage 6 DIAGNOSTIC 62, AMENDMENT 1's remedy at the reactant end of S_n03_k1's held chain (A1.4; %s). Job %s. Its steps, in order: H%s_n03_rirc, its six single points, H%s_n03_rircfreq." % (NOTE, J, x, x))
        t = once(t, "W=%s/%s\n" % (W_HPC, SRC), "W=%s/%s\n" % (W_HPC, DIR))
        t = once(t, ".running_KR03", ".running_%s" % J, 3)
        t = once(t, 'echo "job=KR03 ', 'echo "job=%s ' % J)
        t = once(t, 'step H_n03_rirc\npoints H_n03_rirc\nquit "every step of KR03 passed" 0\n',
                 'step H%s_n03_rirc\npoints H%s_n03_rirc\nstep H%s_n03_rircfreq\nquit "every step of %s passed" 0\n' % (x, x, x, J))
        assert "KR03" not in t and "d62k" not in t and "cm62k" not in t and '"$W/%s"' % STAGE4 in t
        F["job_%s.pbs" % J] = t
    F["submit.sh"] = SUBMIT % dict(note=NOTE, w=W_HPC, dir=DIR)
    F["INPUT_CHECKSUMS.sha256"] = "".join("%s  %s\n" % (sha_b(F[p].encode()), p) for p in sorted(F))
    return F


SUBMIT = """#!/bin/bash
# submit.sh - submit the two jobs of %(note)s (%(dir)s): MP03 and MM03, each once. Run on hpc1 by block M4.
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
sub MP03
sub MM03
echo "submitted: $(grep -c . "$REC") of 2"
"""


def main():
    if len(sys.argv) != 3:
        sys.exit("usage: python3 cs6_d62m_prepare.py <results repository>/phase2.2/cs_stage6 <empty output folder>")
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
    print("C0-C12: %s %.4f A; Hp start %.4f A; Hm start %.4f A" % (END, facts["C0_C12"], facts["C0_C12_p"], facts["C0_C12_m"]))
    print("O7-C8: %s %.4f A; Hp start %.4f A; Hm start %.4f A" % (END, facts["O7_C8"], facts["O7_C8_p"], facts["O7_C8_m"]))
    print("INPUT_CHECKSUMS.sha256 sha256 %s" % sha_b(F["INPUT_CHECKSUMS.sha256"].encode()))


if __name__ == "__main__":
    main()
