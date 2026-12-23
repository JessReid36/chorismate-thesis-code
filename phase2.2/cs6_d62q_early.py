#!/usr/bin/env python3
"""cs6_d62q_early.py - AN EARLY LOOK at the starting path of the first band of the second set of inputs (d62q) of
STAGE 6, DIAGNOSTIC 62, round 3, part 2c (STAGE6_DIAGNOSTIC62_NOTE14_20261223.txt, section 4).

   python3 cs6_d62q_early.py <results repository>/phase2.2/cs_stage6 <folder>

The folder is what cs6_d62q_firstjob.sh look brought from hpc1 minutes after the band started:
   initial_path.xyz  ORCA's job_initial_path_trj.xyz, the comment line of each geometry replaced by its number
   job.out.sofar     the band's output so far, down to ORCA's line "Starting iterations:" if it is there yet

IT IS NOT THE FIRST-JOB CHECK and decides nothing in the text. The first set's band ran fifteen hours before its
check showed that ORCA had turned the product end as a rigid body while making its starting path. ORCA writes the
starting path before its costly steps, so this look says within minutes whether the two ends of the starting path
are where they were relaxed, with the same limits as the check's K1 and K3 (b) (NOTE 13, section 4): every sphere
within 1.0e-5 A of D56's place, every atom of the first and of the last geometry within 1.0e-5 A of the committed
end as it lies. It reads geometries and ORCA's settings lines; no energy of the band. Its word is one of:
   EARLY LOOK: BOTH ENDS OF THE STARTING PATH ARE IN PLACE
   EARLY LOOK: NOT IN PLACE (and what is not)
If the ends are in place the band runs on and the first-job check is made after its first round, as NOTE 13 has it.

Python 3.6, standard library.
"""
import hashlib
import os
import re
import sys

PIN_NOTE14 = "d396c36e66ca1f0995d1ba581172b84fbc2b9320ca4805f82381e29562aaa5f1"
PIN_INPUTS = "ce0cfb44ae679f761fd512096d9a6b2064de196ed9476415d24a2b0134bafcfe"
NOTE14 = "STAGE6_DIAGNOSTIC62_NOTE14_20261223.txt"
TAG, NSPH = "06", 6
TOL = 1.0e-5
LABELS = ("Generation of initial path", "Remove global transl. and rot.", "Minimization of RMSD: Rotation",
          "Minimization of RMSD: Translation type", "Center fixed to origin", "Remove external force")


def stop(msg):
    sys.stderr.write("STOPPED: " + msg + "\n")
    sys.exit(1)


def sha_of(path):
    with open(path, "rb") as f:
        return hashlib.sha256(f.read()).hexdigest()


def dist(a, b):
    return ((a[0] - b[0]) ** 2 + (a[1] - b[1]) ** 2 + (a[2] - b[2]) ** 2) ** 0.5


def centroid(xyz):
    n = float(len(xyz))
    return (sum(p[0] for p in xyz) / n, sum(p[1] for p in xyz) / n, sum(p[2] for p in xyz) / n)


def one_xyz(path):
    with open(path) as f:
        lines = f.read().splitlines()
    n = int(lines[0].split()[0])
    return [l.split()[0] for l in lines[2:2 + n]], [tuple(float(v) for v in l.split()[1:4]) for l in lines[2:2 + n]]


def frames(path):
    """the complete geometries of a many-geometry xyz file"""
    with open(path) as f:
        lines = f.read().splitlines()
    out, i = [], 0
    while i < len(lines):
        try:
            n = int(lines[i].split()[0])
            xyz = [tuple(float(v) for v in l.split()[1:4]) for l in lines[i + 2:i + 2 + n]]
        except (ValueError, IndexError):
            break
        if len(xyz) < n or any(len(p) != 3 for p in xyz):
            break
        out.append(xyz)
        i += n + 2
    return out


def against(xyz, end, el):
    """the 24 atoms of a geometry against a committed end as they lie"""
    far = max(range(24), key=lambda k: dist(xyz[k], end[k]))
    ca, cb = centroid(xyz[:24]), centroid(end[:24])
    shift = (ca[0] - cb[0], ca[1] - cb[1], ca[2] - cb[2])
    moved = [(p[0] - shift[0], p[1] - shift[1], p[2] - shift[2]) for p in xyz[:24]]
    rest = max(dist(moved[k], end[k]) for k in range(24))
    shape = max(abs(dist(xyz[i], xyz[j]) - dist(end[i], end[j])) for i in range(24) for j in range(i))
    return dist(xyz[far], end[far]), "%s%d" % (el[far], far), dist(ca, cb), rest, shape


def main():
    if len(sys.argv) != 3:
        stop("usage: cs6_d62q_early.py <results repository>/phase2.2/cs_stage6 <folder>")
    S6, T = sys.argv[1], sys.argv[2]
    if sha_of(os.path.join(S6, NOTE14)) != PIN_NOTE14 \
            or sha_of(os.path.join(S6, "d62q", "INPUT_CHECKSUMS.sha256")) != PIN_INPUTS:
        stop("NOTE 14 or the inputs of d62q are not the committed ones")
    band = os.path.join(S6, "d62q", "Q_n%s_band" % TAG)
    el, start = one_xyz(os.path.join(band, "start.xyz"))
    el_e, end = one_xyz(os.path.join(band, "end.xyz"))
    with open(os.path.join(S6, "d62f", "charges", "n%s.pc" % TAG)) as f:
        pc = f.read().splitlines()
    places = [tuple(float(v) for v in l.split()[1:4]) for l in pc[1:1 + NSPH]]
    if len(start) != 24 + NSPH or len(end) != 24 + NSPH or el != el_e or len(places) != NSPH:
        stop("the committed ends of the band do not hold 24 atoms and %d spheres" % NSPH)
    path = frames(os.path.join(T, "initial_path.xyz"))
    head = []
    if os.path.exists(os.path.join(T, "job.out.sofar")):
        with open(os.path.join(T, "job.out.sofar"), errors="replace") as f:
            head = f.read().splitlines()

    print("AN EARLY LOOK at the starting path of Q_n06_band (d62q), by cs6_d62q_early.py under")
    print("STAGE6_DIAGNOSTIC62_NOTE14_20261223.txt, section 4. It is not the first-job check and decides nothing in the")
    print("text. No energy of the band is read.")
    print("   initial_path.xyz sha256 %s" % sha_of(os.path.join(T, "initial_path.xyz")))
    print()
    print("ORCA'S OWN LINES so far (its words, as printed):")
    for label in LABELS:
        vals = sorted(set(l.split("....", 1)[1].strip()[:60] for l in head
                          if l.strip().startswith(label) and "...." in l))
        print("   %-40s %s" % (label, "; ".join(vals) if vals else "(not printed yet)"))
    warn = sorted(set(re.sub(r"\s+", " ", l).strip() for l in head if "Product seems to be less converged" in l
                      or "Reactant seems to be less converged" in l))
    print("   ORCA's warning on an end point: " + (" | ".join(warn) if warn else "none printed so far"))
    print()
    ok_n = len(path) >= 2 and all(len(x) == 24 + NSPH for x in path)
    print("THE STARTING PATH: %d complete geometries%s" % (len(path), "" if ok_n else
                                                         " (not at least two geometries of %d atoms)" % (24 + NSPH)))
    if not ok_n:
        print()
        print("EARLY LOOK: NOT IN PLACE (the starting path could not be read as geometries of %d atoms)" % (24 + NSPH))
        return
    worst = max(dist(x[24 + k], places[k]) for x in path for k in range(NSPH))
    spheres = worst <= TOL
    print("   the spheres, in every geometry, against D56's places (limit %.1e A): the furthest %.1e A: %s"
          % (TOL, worst, "in place" if spheres else "MOVED"))
    words = []
    for name, xyz, ref in (("first", path[0], start), ("last", path[-1], end)):
        far, who, shift, rest, shape = against(xyz, ref, el)
        good = far <= TOL
        words.append(good)
        print("   the %s geometry against the committed %s end as it lies (limit %.1e A): the atom furthest from its"
              % (name, "reactant" if name == "first" else "product", TOL))
        print("       place %.6f A (%s): %s. Its centroid lies %.6f A from the committed end's; with that shift"
              % (far, who, "in place" if good else "NOT IN PLACE", shift))
        print("       taken off the furthest atom is %.6f A away; the largest change of a distance between two of its"
              % rest)
        print("       atoms is %.6f A." % shape)
    c0 = centroid(start[:24])
    print("   centroids of the geometries from the reactant end's (A): "
          + " ".join("%.3f" % dist(centroid(x[:24]), c0) for x in path)
          + "; the committed ends lie %.3f A apart" % dist(centroid(end[:24]), c0))
    print()
    if spheres and all(words):
        print("EARLY LOOK: BOTH ENDS OF THE STARTING PATH ARE IN PLACE")
    else:
        what = ([] if spheres else ["a sphere"]) + ([] if words[0] else ["the reactant end"]) \
            + ([] if words[1] else ["the product end"])
        print("EARLY LOOK: NOT IN PLACE (" + ", ".join(what) + ")")


if __name__ == "__main__":
    main()
