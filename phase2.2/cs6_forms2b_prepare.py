#!/usr/bin/env python3
"""cs6_forms2b_prepare.py - form the inputs of STAGE 6, FORMS TEST 2B from committed files.

FORMS TEST 2 read its run H_freq, the numerical frequencies of the substrate held at three of
its atoms, as CHECK FAILED: the check expected 63 displacements and ORCA printed 126. The
expected number was wrong (STAGE6_FORMS_TEST2B_20261130.txt, section 1). FORMS TEST 2B makes that
one run again, from the same three input files byte for byte, to be read under a check that is
stated before the run. This program writes its inputs. It computes nothing and reads no output.
The sphere of the run carries NO charge: no number of a design is formed.

usage:
   python3 cs6_forms2b_prepare.py --res <results repository> --out <folder to write forms2b into>
The reader cs6_forms2b.py calls build() and stops unless the committed forms2b/ is what build() gives.
"""
import argparse, hashlib, os, sys

S6REL = "phase2.2/cs_stage6"
DIR = "forms2b"
SRC = "forms2/H_freq"                                   # the committed run this one repeats
HPC = "/home/18660916/system_development/phase2.2/cs_stage6/" + DIR
NSUB = 24
ANCHORS = (4, 15, 23)                                   # C4, C15, O23, as in FORMS TEST 2
MOVING = tuple(i for i in range(NSUB) if i not in ANCHORS)
INPUTS = ("job.inp", "combined.xyz", "site.ORCAFF.prms")

# run, job, cap in seconds, level, state, spheres, what form it tests
RUNS = [
    ("H_freq", "F1", 3600, "SMALL", "TS", "far", "held numerical frequencies, the committed input of forms2/H_freq byte for byte (expects central differences, 21 displaced atoms, 126 displacements, and job.hess of 72 and 24)"),
]
JOBS = ("F1",)


def rdb(p):
    with open(p, "rb") as f:
        return f.read()


def build(S6):
    """every file of forms2b/, as {relative path: text}"""
    listed = {}
    for l in rdb(os.path.join(S6, "forms2/INPUT_CHECKSUMS.sha256")).decode().split("\n"):
        if l.strip():
            h, p = l.split(None, 1)
            listed[p.strip()] = h
    F = {}
    for f in INPUTS:
        b = rdb(os.path.join(S6, SRC, f))
        # the file is the one FORMS TEST 2 committed before its jobs and hpc1 ran
        assert listed.get("H_freq/" + f) == hashlib.sha256(b).hexdigest(), "forms2/H_freq/%s is not the file of forms2's INPUT_CHECKSUMS.sha256" % f
        F["H_freq/" + f] = b.decode()
    inp = F["H_freq/job.inp"].split("\n")
    assert inp[0] == "! HF STO-3G TightSCF QMMM NumFreq"
    assert "  ActiveAtoms {%s} end" % " ".join(str(i) for i in MOVING) in inp
    assert "  OptRegion_FixedAtoms {%s} end" % " ".join(str(i) for i in ANCHORS) in inp
    assert inp[-2] == "* xyzfile -2 1 combined.xyz" and inp[-1] == ""
    assert int(F["H_freq/combined.xyz"].split("\n")[0]) == NSUB + 1
    F["RUNS.tsv"] = "run\tjob\tcap_s\tlevel\tstate\tspheres\tform\n" + "".join("%s\t%s\t%d\t%s\t%s\t%s\t%s\n" % r for r in RUNS)
    for j in JOBS:
        F["run_%s.pbs" % j] = pbs(j)
    assert sorted(set(p.split("/")[0] for p in F if "/" in p)) == sorted(r[0] for r in RUNS)
    F["INPUT_CHECKSUMS.sha256"] = "".join("%s  %s\n" % (hashlib.sha256(F[p].encode()).hexdigest(), p) for p in sorted(F))
    return F


def pbs(j):
    # the job's name, cm_f2b_f1, is nine characters: a queue listing that cuts names at ten shows it whole,
    # and the harvest looks for the whole name in that listing
    mine = [r for r in RUNS if r[1] == j]
    t = """#!/bin/bash
#PBS -N cm_f2b_%s
#PBS -l select=1:ncpus=8:mem=48gb
#PBS -l walltime=01:30:00
#PBS -m ae
#PBS -M 18660916@sun.ac.za
#PBS -j oe
#PBS -o %s/run_%s.pbs.out
# Stage 6 FORMS TEST 2B: the held numerical frequencies of FORMS TEST 2 once more, to be read under a
# check that was stated before the run. Job %s of 1. It makes %d run (name, cap in s).
# No -q: the allocation is automatic. The job script is the committed run_F1.pbs of forms2 with its names,
# its runs and its walltime changed (the same run took ORCA 14 minutes 37 seconds in forms2).
# No run is made twice: submitted again, it makes only the runs whose folder holds no output yet (D44 NOTE 3).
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
""" % (j.lower(), HPC, j, j, len(mine), HPC, j, j, j)
    for r in mine:
        t += "run %s %d\n" % (r[0], r[2])
    t += 'echo "end=$(date)"\n'
    t += "n=0; for r in %s; do grep -q 'ORCA TERMINATED NORMALLY' \"$W/$r/job.out\" 2>/dev/null && n=$((n+1)); done\n" % " ".join(r[0] for r in mine)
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
        os.makedirs(os.path.dirname(os.path.join(dst, p)), exist_ok=True)
        with open(os.path.join(dst, p), "w", newline="") as f:
            f.write(F[p])
    print("wrote %d files into %s: %d run in %d job" % (len(F), dst, len(RUNS), len(JOBS)))


if __name__ == "__main__":
    main()
