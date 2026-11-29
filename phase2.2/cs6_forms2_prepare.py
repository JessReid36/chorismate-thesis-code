#!/usr/bin/env python3
"""cs6_forms2_prepare.py - form the inputs of STAGE 6, FORMS TEST 2 from committed files.

The pilot relaxation (DIAGNOSTIC 62) needs forms of input that have not run on hpc1: the substrate
held at three of its atoms (4, 15, 23) with "OptRegion_FixedAtoms", in an optimisation, a
transition-state search, a frequency calculation and an IRC; the control run through QMMM with one
sphere of no charge far away; the sphere files for 3, 6 and 10 spheres; a gradient through QMMM;
and one job that waits on another and takes a file from it. This program writes those inputs. It
computes nothing and reads no output. Every geometry, sphere position and protocol line is taken
from a committed file. Every sphere written here carries NO charge: no number of a design is formed.

usage:
   python3 cs6_forms2_prepare.py --res <results repository> --out <folder to write forms2 into>
The reader cs6_forms2.py calls build() and stops unless the committed forms2/ is what build() gives.
"""
import argparse, hashlib, os, sys

S6REL = "phase2.2/cs_stage6"
DIR = "forms2"
HPC = "/home/18660916/system_development/phase2.2/cs_stage6/" + DIR
NSUB = 24
ANCHORS = (4, 15, 23)                                   # C4, C15, O23 (DIAGNOSTIC 62, section 0, item B)
MOVING = tuple(i for i in range(NSUB) if i not in ANCHORS)
FAR = 40.0                                              # A along +x from the centroid of the frame-42436 R
SMALL = "HF STO-3G"                                     # a level chosen only to be quick; its energies mean nothing
WORKING = "! CAM-B3LYP D3BJ def2-SVPD def2/J RIJCOSX TightSCF"
DESIGNS = (("n03", "S_n03_k1", 3), ("n06", "S_n06_k1", 6), ("n10", "S_n10_k1", 10))

# run, job, cap in seconds, level, state, spheres, what form it tests
RUNS = [
    ("G_R", "F1", 1800, "WORK", "R", "far", "the control through QMMM with one sphere of no charge 40 A away, at the working level, at R"),
    ("G_TS", "F1", 1800, "WORK", "TS", "far", "the same at TS"),
    ("H_opt_C", "F1", 600, "SMALL", "R", "far", "held optimisation in Cartesians (reactant side), the control with the far sphere"),
    ("H_opt_n03", "F1", 600, "SMALL", "R", "n03", "held optimisation in Cartesians with the 3-sphere file, every charge zero"),
    ("H_opt_n06", "F1", 600, "SMALL", "R", "n06", "held optimisation in Cartesians with the 6-sphere file, every charge zero"),
    ("H_opt_n10", "F1", 600, "SMALL", "R", "n10", "held optimisation in Cartesians with the 10-sphere file, every charge zero"),
    ("Q_engrad", "F1", 600, "SMALL", "R", "n03", "energy and gradient through QMMM with spheres (expects job.engrad with 27 atoms)"),
    ("H_ts", "F1", 3600, "SMALL", "TS", "far", "held transition-state search in ORCA's internal coordinates, Calc_Hess and Hybrid_Hess over the 21 moving atoms"),
    ("H_freq", "F1", 3600, "SMALL", "TS", "far", "held numerical frequencies (expects 63 displacements and job.hess)"),
    ("H_irc", "F2", 1800, "SMALL", "TS", "far", "held IRC that reads the Hessian of H_freq, in a job that waits on the first"),
]
JOBS = ("F1", "F2")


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
    """the committed force-field file with its sphere rows replaced: the 24 substrate rows and every other
    line byte for byte, one row for each sphere written as cs6_relaxA.py writes it (the Lennard-Jones numbers
    are those of the template's first sphere row)."""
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


def qmmm(held=True):
    t = "%qmmm\n  QMAtoms {0:23} end\n"
    if held:
        t += "  ActiveAtoms %s end\n  OptRegion_FixedAtoms %s end\n" % (braces(MOVING), braces(ANCHORS))
    return t + '  ORCAFFFilename "site.ORCAFF.prms"\nend\n'


def build(S6):
    """every file of forms2/, as {relative path: text}"""
    geo = {"R": atom_lines(rd(os.path.join(S6, "d56/SV_C_ctl_R/substrate.xyz"))), "TS": atom_lines(rd(os.path.join(S6, "d56/SV_C_ctl_TS/substrate.xyz")))}
    # D56's geometries are the frame's own
    assert geo["R"] == atom_lines(rd(os.path.join(S6, "frame_42436/reactant_qm.xyz")))
    assert geo["TS"] == atom_lines(rd(os.path.join(S6, "frame_42436/transition_state_qm.xyz")))
    xyz = [[float(x) for x in a.split()[1:4]] for a in geo["R"]]
    cen = [sum(r[c] for r in xyz) / NSUB for c in range(3)]
    far = (cen[0] + FAR, cen[1], cen[2])
    for st in ("R", "TS"):
        for a in geo[st]:
            p = [float(x) for x in a.split()[1:4]]
            assert sum((p[c] - far[c]) ** 2 for c in range(3)) ** 0.5 > 30.0
    # the places of the designs' spheres, from D56's committed inputs; the charges are read only to be counted
    place = {"far": [far]}
    for tag, design, n in DESIGNS:
        pr = read_pc(rd(os.path.join(S6, "d56/SV_%s_di_R/pc.pc" % design)))
        pt = read_pc(rd(os.path.join(S6, "d56/SV_%s_di_TS/pc.pc" % design)))
        assert pr == pt and len(pr) == n and all(abs(abs(q) - 0.25) < 1e-12 for q, _ in pr)
        place[tag] = [p for _, p in pr]
    # the force-field file: the committed one of relax/n10_A, which this builder must reproduce byte for byte
    tmpl = rd(os.path.join(S6, "relax/n10_A/R_opt/site.ORCAFF.prms"))
    L = tmpl.split("\n")
    i = L.index("$atoms")
    own = [float(r.split()[2]) for r in L[i + 2 + NSUB:i + 2 + int(L[i + 1].split()[0])]]
    assert prms(tmpl, own) == tmpl, "the builder does not reproduce the committed relax/n10_A sphere file"
    # the committed protocol lines this test is built from
    r_opt = rd(os.path.join(S6, "relax/n10_A/R_opt/job.inp")).split("\n")
    ts_opt = rd(os.path.join(S6, "relax/n10_A/TS_opt2/job.inp")).split("\n")
    r_sp = rd(os.path.join(S6, "relax/n10_A/R_sp/job.inp")).split("\n")
    ctl = rd(os.path.join(S6, "d56/SV_C_ctl_R/job.inp")).split("\n")
    irc = rd(os.path.join(S6, "../../05_qmmm/24_sp_barriers/f42436_r6/irc/irc.inp")).split("\n")
    assert r_opt[0] == "! B3LYP D3BJ def2-SVP def2/J RIJCOSX TightSCF QMMM Opt" and r_opt[1:4] == ["%maxcore 3000", "%pal nprocs 8 end", "%scf MaxIter 250 end"]
    assert r_opt[4:9] == ["%geom", "  MaxIter 1000", "  coordsys cartesian", "  ProjectTR false", "end"]
    assert ts_opt[0] == "! B3LYP D3BJ def2-SVP def2/J RIJCOSX TightSCF QMMM OptTS NumFreq" and ts_opt[4:7] == ["%geom", "  MaxIter 1000", "  Calc_Hess true"]
    assert ts_opt[7].startswith("  Hybrid_Hess {0 1 2") and ts_opt[8] == "end"
    assert r_sp[0] == "! B3LYP D3BJ def2-SVP def2/J RIJCOSX TightSCF QMMM EnGrad"
    assert ctl[0] == WORKING and ctl[1:7] == ["%maxcore 3000", "%pal nprocs 8 end", "%scf", "  MaxIter 300", "  STABPerform true", "end"] and ctl[7] == "* xyzfile -2 1 substrate.xyz"
    assert irc[0] == "! QMMM B3LYP D3BJ def2-SVP def2/J RIJCOSX IRC TightSCF"
    assert irc[4:11] == ["%irc", "  MaxIter 100", "  Direction both", "  InitHess read", '  Hess_Filename "freq.hess"', "  hessMode 0", "end"]
    common = "%maxcore 3000\n%pal nprocs 8 end\n%scf MaxIter 250 end\n"
    star = "* xyzfile -2 1 combined.xyz\n"

    def inp(run):
        if run in ("G_R", "G_TS"):          # D56's committed control input, QMMM added, the held block, the combined geometry
            return WORKING + " QMMM\n" + "\n".join(ctl[1:7]) + "\n" + qmmm() + star
        if run.startswith("H_opt"):         # relax/n10_A/R_opt: the level, MaxIter and the held block changed
            return "! %s TightSCF QMMM Opt\n" % SMALL + common + "%geom\n  MaxIter 2\n  coordsys cartesian\n  ProjectTR false\nend\n" + qmmm() + star
        if run == "Q_engrad":               # relax/n10_A/R_sp: the level changed; no atom is held in a gradient
            return "! %s TightSCF QMMM EnGrad\n" % SMALL + common + qmmm(held=False) + star
        if run == "H_ts":                   # relax/n10_A/TS_opt2 without NumFreq (two cycles cannot converge): level, MaxIter, Hybrid_Hess, held block
            return "! %s TightSCF QMMM OptTS\n" % SMALL + common + "%%geom\n  MaxIter 2\n  Calc_Hess true\n  Hybrid_Hess %s end\nend\n" % braces(MOVING) + qmmm() + star
        if run == "H_freq":
            return "! %s TightSCF QMMM NumFreq\n" % SMALL + common + qmmm() + star
        if run == "H_irc":                  # f42436_r6/irc/irc.inp: the level, MaxIter, the cores and the held block changed
            return "! QMMM %s IRC TightSCF\n" % SMALL + common + '%irc\n  MaxIter 3\n  Direction both\n  InitHess read\n  Hess_Filename "freq.hess"\n  hessMode 0\nend\n' + qmmm() + star
        raise KeyError(run)

    F = {}
    for run, job, cap, level, state, sph, form in RUNS:
        F["%s/job.inp" % run] = inp(run)
        F["%s/combined.xyz" % run] = combined(geo[state], place[sph])
        F["%s/site.ORCAFF.prms" % run] = prms(tmpl, [0.0] * len(place[sph]))
    F["RUNS.tsv"] = "run\tjob\tcap_s\tlevel\tstate\tspheres\tform\n" + "".join("%s\t%s\t%d\t%s\t%s\t%s\t%s\n" % r for r in RUNS)
    for j in JOBS:
        F["run_%s.pbs" % j] = pbs(j)
    assert sorted(set(p.split("/")[0] for p in F if "/" in p)) == sorted(r[0] for r in RUNS)
    F["INPUT_CHECKSUMS.sha256"] = "".join("%s  %s\n" % (hashlib.sha256(F[p].encode()).hexdigest(), p) for p in sorted(F))
    return F


def pbs(j):
    mine = [r for r in RUNS if r[1] == j]
    t = """#!/bin/bash
#PBS -N cm_forms2_%s
#PBS -l select=1:ncpus=8:mem=48gb
#PBS -l walltime=06:00:00
#PBS -m ae
#PBS -M 18660916@sun.ac.za
#PBS -j oe
#PBS -o %s/run_%s.pbs.out
# Stage 6 FORMS TEST 2: does ORCA accept each new form of input that the pilot relaxation needs.
# Job %s of 2. It makes %d run(s) in the order below (name, cap in s); a run that fails does not stop the ones after it.
# No -q: the allocation is automatic. The job script is the committed run_F1.pbs of forms1 with its names, runs and
# caps changed; F2 is submitted to wait on F1 and takes the Hessian file that F1's run H_freq wrote.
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
    if j == "F2":
        t += """if [ -e "$W/H_irc/freq.hess" ]; then echo "H_irc has a freq.hess already: not copied again"
elif [ -s "$W/H_freq/job.hess" ]; then cp "$W/H_freq/job.hess" "$W/H_irc/freq.hess"; echo "H_irc freq.hess copied from H_freq/job.hess cp_exit=$?"
else echo "H_irc: H_freq wrote no job.hess; the run is made without it and ORCA will say so"; fi
"""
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
        with open(os.path.join(dst, p), "w") as f:
            f.write(F[p])
    print("wrote %d files into %s: %d runs in %d jobs" % (len(F), dst, len(RUNS), len(JOBS)))


if __name__ == "__main__":
    main()
