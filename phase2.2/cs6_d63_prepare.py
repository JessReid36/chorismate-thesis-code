#!/usr/bin/env python3
"""cs6_d63_prepare.py - form the inputs of STAGE 6, DIAGNOSTIC 63 from committed files.

The frozen path of frame 42436: the substrate without charges, and with the charges of S_n03_k1,
S_n06_k1 and S_n10_k1, at 28 geometries of the frame's committed IRC and at the frame's P. Nothing
moves. D56 read these systems at R and at TS only. This program writes the inputs. It computes
nothing and reads no output.

   C runs (29):  the substrate without charges at each of the 29 geometries, in D56's committed
                 control input, each followed by orca_vpot at the 2626 sites (d33a/points.xyz),
                 as DIAGNOSTIC 58's E runs were.
   N runs (87):  the dianion with a design's charges at each of the 29 geometries, in D56's
                 committed input of that design, unchanged, with its committed pc.pc.

The 28 path geometries are taken out of the committed archive
05_qmmm/24_sp_barriers/f42436_r8_a1/hpc_text_outputs_2_irc.tar.xz: of the 27 on the reactant's side
every second one, of the 62 on the product's side every fifth one, and the last of each side. The
transform of the frame is the identity (frame_42436/transform.txt), so they lie where the grid lies.

usage:
   python3 cs6_d63_prepare.py --res <results repository> --out <folder to write d63 into>
The reader cs6_d63.py calls build() and stops unless the committed d63/ is what build() gives.
"""
import argparse, hashlib, io, os, sys, tarfile

S6REL = "phase2.2/cs_stage6"
DIR = "d63"
HPC = "/home/18660916/system_development/phase2.2/cs_stage6/" + DIR
ARC = "05_qmmm/24_sp_barriers/f42436_r8_a1/hpc_text_outputs_2_irc.tar.xz"
ARC_SHA = "ca0e01a6b1110693"                 # the first 16 characters of the archive's sha256 on 29 November 2026
MEMBER = "05_qmmm/24_sp_barriers/f42436_r8_a1/irc/irc_IRC_%s.QMRegion_trj.xyz"
N_SIDE = {"F": 27, "B": 62}                  # F runs from the TS to the reactant, B from the TS to the product
STEP = {"F": 2, "B": 5}
DESIGNS = (("n03", "S_n03_k1"), ("n06", "S_n06_k1"), ("n10", "S_n10_k1"))
CAP = 1800                                   # s, D56's cap of a run at the working level
NSUB = 24


def rd(p):
    with open(p) as f:
        return f.read()


def picked(side):
    n = N_SIDE[side]
    return sorted(set(list(range(0, n, STEP[side])) + [n - 1]))


def points():
    """the 29 geometries in the order of the path from R to P: (label, side, index); the frame's R and TS are D56's"""
    out = [("r%02d" % i, "F", i) for i in reversed(picked("F"))]
    out += [("p%02d" % i, "B", i) for i in picked("B")]
    return out + [("P", None, None)]


def irc_frames(repo):
    """{side: [frame, ...]}, each frame a list of (element, x, y, z) as the committed file prints them"""
    path = os.path.join(repo, ARC)
    with open(path, "rb") as f:
        raw = f.read()
    assert hashlib.sha256(raw).hexdigest()[:16] == ARC_SHA, "the committed IRC archive is not the one this program was written for"
    out = {}
    with tarfile.open(fileobj=io.BytesIO(raw), mode="r:xz") as t:
        for side in ("F", "B"):
            L = t.extractfile(MEMBER % side).read().decode().split("\n")
            fr, i = [], 0
            while i < len(L) and L[i].strip():
                n = int(L[i])
                assert n == NSUB
                fr.append([(c[0], float(c[1]), float(c[2]), float(c[3])) for c in (l.split() for l in L[i + 2:i + 2 + n])])
                i += n + 2
            assert len(fr) == N_SIDE[side], (side, len(fr))
            out[side] = fr
    return out


def runs():
    """(run, job, cap, system, point) in the order the jobs make them"""
    P = [p[0] for p in points()]
    out = [("C_%s" % p, "C", CAP, "control", p) for p in P]
    for tag, design in DESIGNS:
        out += [("%s_%s" % (tag, p), tag.upper(), CAP, design, p) for p in P]
    assert len(out) == 116 and len(set(r[0] for r in out)) == 116
    return out, ["C"] + [tag.upper() for tag, _ in DESIGNS]


def build(S6):
    """every file of d63/, as {relative path: text}"""
    repo = os.path.normpath(os.path.join(S6, "..", ".."))
    d56 = os.path.join(S6, "d56")
    subR = rd(os.path.join(d56, "SV_C_ctl_R/substrate.xyz"))
    elem = [l.split()[0] for l in subR.split("\n")[2:2 + NSUB]]
    FR = irc_frames(repo)
    for side in FR:
        for f in FR[side]:
            assert [a[0] for a in f] == elem, "an IRC geometry does not hold the substrate's atoms in D56's order"
    # the transform of the frame is the identity, so the IRC's geometries lie where the grid lies
    T = [l.split() for l in rd(os.path.join(S6, "frame_42436/transform.txt")).split("\n") if l.strip() and not l.startswith("#")]
    assert [[float(v) for v in r] for r in T] == [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0], [0.0, 0.0, 0.0]]
    subP = rd(os.path.join(S6, "d33a/sp_42436_P/substrate.xyz"))
    at = lambda t: [l.split() for l in t.split("\n")[2:2 + NSUB]]
    assert at(subP) == at(rd(os.path.join(S6, "frame_42436/product_qm.xyz"))), "d33a's P is not the frame's product"
    geo = {}
    for label, side, i in points():
        if side is None:
            geo[label] = subP
        else:
            geo[label] = "%d\nd63: frame 42436, geometry %d of %d of the committed irc_IRC_%s.QMRegion_trj.xyz (f42436_r8_a1)\n" % (NSUB, i + 1, N_SIDE[side], side) + \
                "".join("  %-2s %24.14f %21.14f %21.14f\n" % a for a in FR[side][i])
    ctl = rd(os.path.join(d56, "SV_C_ctl_R/job.inp"))
    assert ctl == rd(os.path.join(d56, "SV_C_ctl_TS/job.inp"))
    R, J = runs()
    F = {}
    for r, j, c, system, p in R:
        if system == "control":
            F[r + "/job.inp"] = ctl
        else:
            src = os.path.join(d56, "SV_%s_di_R" % system)
            assert rd(os.path.join(src, "job.inp")) == rd(os.path.join(d56, "SV_%s_di_TS/job.inp" % system))
            assert rd(os.path.join(src, "pc.pc")) == rd(os.path.join(d56, "SV_%s_di_TS/pc.pc" % system))
            F[r + "/job.inp"] = rd(os.path.join(src, "job.inp"))
            F[r + "/pc.pc"] = rd(os.path.join(src, "pc.pc"))
        F[r + "/substrate.xyz"] = geo[p]
    F["points.xyz"] = rd(os.path.join(S6, "d33a/points.xyz"))
    F["RUNS.tsv"] = "run\tjob\tcap_s\tsystem\tpoint\n" + "".join("%s\t%s\t%d\t%s\t%s\n" % x for x in R)
    F["PATH.tsv"] = "point\tside\tgeometry_of_the_irc_file\n" + "".join("%s\t%s\t%s\n" % (l, {"F": "reactant", "B": "product", None: "the frame's P"}[s], "-" if i is None else "%d of %d" % (i + 1, N_SIDE[s])) for l, s, i in points())
    for j in J:
        F["run_%s.pbs" % j] = pbs(j, [(r, c) for r, jj, c, _, _ in R if jj == j], len(J))
    F["INPUT_CHECKSUMS.sha256"] = "".join("%s  %s\n" % (hashlib.sha256(F[p].encode()).hexdigest(), p) for p in sorted(F))
    return F


def pbs(j, mine, njobs):
    pot = j == "C"
    t = """#!/bin/bash
#PBS -N cm_d63_%s
#PBS -l select=1:ncpus=8:mem=48gb
#PBS -l walltime=24:00:00
#PBS -m ae
#PBS -M 18660916@sun.ac.za
#PBS -j oe
#PBS -o %s/run_%s.pbs.out
# Stage 6 DIAGNOSTIC 63: the frozen path of frame 42436, without charges and with the charges of three of D56's designs.
# Job %s of %d. It makes %d runs in the order below (name, cap in s)%s; a run that fails does not stop the ones after it.
# No -q: the allocation is automatic and walltime 24:00:00 routes to day. The job script is DIAGNOSTIC 58's committed
# one with its names, runs and caps changed. No run is made twice:
#   submitted again, it makes only the runs whose folder holds no output yet (D44 NOTE 3).
export PATH="/apps/openmpi/4.1.1/bin:$PATH"
export LD_LIBRARY_PATH="/home/apps2/ORCA/6.0.1/lib:/apps/openmpi/4.1.1/lib:/apps/mambaforge/envs/medaka/lib:${LD_LIBRARY_PATH:-}"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
ORCA=/home/apps2/ORCA/6.0.1
W=%s
cd "$W" || exit 1
if ! mkdir .running_%s 2>/dev/null; then echo "FAIL: another job holds .running_%s in $W"; exit 1; fi
trap 'rmdir "$W/.running_%s" 2>/dev/null' EXIT
echo "host=$(hostname) start=$(date)"
echo "free memory at start:"; free -g | head -2
run() {
  d="$W/$1"
  if [ -e "$d/job.out" ]; then echo "$1 has an output already: not run again"
  else ( cd "$d" && timeout -k 10 "$2" "$ORCA/orca" job.inp > job.out 2>&1 </dev/null ); echo "$1 orca_exit=$? normal=$(grep -c 'ORCA TERMINATED NORMALLY' "$d/job.out") $(date)"; fi
}
""" % (j.lower(), HPC, j, j, njobs, len(mine), ", each followed by orca_vpot at the 2626 sites" if pot else "", HPC, j, j, j)
    if pot:
        t += """vpot() {
  d="$W/$1"; pts="$W/points.xyz"
  if [ -e "$d/vpot.log" ]; then echo "$1 vpot has a log already: not run again"; return; fi
  if ! grep -q "ORCA TERMINATED NORMALLY" "$d/job.out" 2>/dev/null; then echo "$1 vpot skipped, run not normal"; return; fi
  ( cd "$d" && "$ORCA/orca_vpot" job.gbw job.scfp "$pts" vpot.out job > vpot.log 2>&1 )
  echo "$1 vpot_exit=$? lines=$(wc -l < "$d/vpot.out" 2>/dev/null || echo 0) expected=2627"
}
"""
    for r, c in mine:
        t += "run %s %d\n" % (r, c)
        if pot:
            t += "vpot %s\n" % r
    t += 'echo "end=$(date)"\n'
    t += "n=0; for r in %s; do grep -q 'ORCA TERMINATED NORMALLY' \"$W/$r/job.out\" 2>/dev/null && n=$((n+1)); done\n" % " ".join(r for r, _ in mine)
    t += 'echo "finished: $n of %d"\n' % len(mine)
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
        os.makedirs(os.path.dirname(os.path.join(dst, p)) or dst, exist_ok=True)
        with open(os.path.join(dst, p), "w") as f:
            f.write(F[p])
    print("wrote %d files into %s: 116 runs in 4 jobs" % (len(F), dst))


if __name__ == "__main__":
    main()
