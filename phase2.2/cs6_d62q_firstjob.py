#!/usr/bin/env python3
"""cs6_d62q_firstjob.py - THE FIRST-JOB CHECK of the first band of the SECOND SET OF INPUTS (d62q;
STAGE6_DIAGNOSTIC62_NOTE14_20261223.txt) of STAGE 6, DIAGNOSTIC 62, round 3, part 2c. It is cs6_d62n_firstjob.py, the
check that read NOT PASSED on the first set, with the folder and the names exchanged and ORCA's line on its
starting-path step printed beside the others; no rule and no limit is changed.
(STAGE6_DIAGNOSTIC62_20261130.txt, section 3, 2c: "THE FIRST BAND GOES ALONE and is checked before any other: the
spheres have not moved, the ends are at rest (section 4, item b's printed numbers), and the band's own force has not had
whole-body motion taken out."). Its rules are those of STAGE6_DIAGNOSTIC62_NOTE13_20261222.txt, section 4, K1 to K3,
fixed and committed before the band was submitted. It reads; it changes nothing; it decides nothing but its own word.

   python3 cs6_d62q_firstjob.py <results repository>/phase2.2/cs_stage6 <snapshot folder>

The snapshot folder is what cs6_d62q_firstjob.sh brought from hpc1 while the band ran:
   job.out.head     the band's output from its first line to ORCA's line "Starting iterations:" (no round of the band)
   initial_path.xyz ORCA's job_initial_path_trj.xyz, the comment line of each geometry replaced by its number
   MEP.xyz          ORCA's job_MEP_trj.xyz (its path so far), treated the same way; it may be absent or cut off
   ROUNDS.txt       how many rounds the output had printed
No energy of a geometry of the band is brought or read: NOTE 13, section 5 (3). The two ends' energies are read from
ORCA's own lines for its end points; they are committed readings already.

Python 3.6, standard library.
"""
import hashlib
import os
import re
import sys

TAG, NSPH = "06", 6
PIN_R2C1 = "2bd63330c91b67c59db3638b26f732a6fb02af9b75e4770adc515e5c47a3d3c2"
PIN_NOTE13 = "bdd0b43268f72616bf08052b350cd98cb9f5b4c599ec2ed8736dd9bb3e55f4ca"
PIN_NOTE14 = "d396c36e66ca1f0995d1ba581172b84fbc2b9320ca4805f82381e29562aaa5f1"
PIN_INPUTS = "ce0cfb44ae679f761fd512096d9a6b2064de196ed9476415d24a2b0134bafcfe"
R2C1 = "STAGE6_DIAGNOSTIC62_ROUND3_2C_PART1_RESULT_20261222.txt"
NOTE13 = "STAGE6_DIAGNOSTIC62_NOTE13_20261222.txt"
NOTE14 = "STAGE6_DIAGNOSTIC62_NOTE14_20261223.txt"
# NOTE 13, section 4, as committed: the ends' own last energies through QMMM, and section 4 (b)'s printed numbers
E_END = {"Reactant": -836.444885458907, "Product": -836.471845689481}
REST = {"Reactant": ("F_n06_rirc", "net force 0.004 kcal/mol/A, net torque about their centre of mass 0.028 kcal/mol",
                     0.004, "last -836.444885458907 Eh"),
        "Product": ("F_n06_pirc", "net force 0.001 kcal/mol/A, net torque about their centre of mass 0.009 kcal/mol",
                    0.001, "last -836.471845689481 Eh")}
REST_CASES = "at rest 0.005 to 0.217 kcal/mol/A; not at rest 13.056, 14.391 and 72.959"
REST_MAX = 0.217
TOL_SPHERE = 1.0e-5      # A   (K1)
TOL_E = 2.0e-6           # Eh  (K2 b)
TOL_F = 1.0e-4           # Eh/Bohr (K2 b)
TOL_PLACE = 1.0e-5       # A   (K3 b)
LINES_K3 = (("Remove external force", "false"), ("Center fixed to origin", "false"),
            ("Minimization of RMSD: Rotation", "never"))
OUT = []


def say(text=""):
    OUT.append(text)


def stop(msg):
    sys.stderr.write("STOPPED: " + msg + "\n")
    sys.exit(1)


def sha_of(path):
    with open(path, "rb") as f:
        return hashlib.sha256(f.read()).hexdigest()


def norm(text):
    return re.sub(r"\s+", " ", text)


def dist(a, b):
    return ((a[0] - b[0]) ** 2 + (a[1] - b[1]) ** 2 + (a[2] - b[2]) ** 2) ** 0.5


def centroid(xyz):
    n = float(len(xyz))
    return (sum(p[0] for p in xyz) / n, sum(p[1] for p in xyz) / n, sum(p[2] for p in xyz) / n)


def one_xyz(path):
    with open(path) as f:
        lines = f.read().splitlines()
    n = int(lines[0].split()[0])
    el = [l.split()[0] for l in lines[2:2 + n]]
    xyz = [tuple(float(v) for v in l.split()[1:4]) for l in lines[2:2 + n]]
    return el, xyz


def frames(path):
    """the complete geometries of a many-geometry xyz file, and how many lines were left over"""
    with open(path) as f:
        lines = f.read().splitlines()
    out, i = [], 0
    while i < len(lines):
        try:
            n = int(lines[i].split()[0])
        except (ValueError, IndexError):
            break
        block = lines[i + 2:i + 2 + n]
        if len(block) < n:
            break
        try:
            xyz = [tuple(float(v) for v in l.split()[1:4]) for l in block]
        except ValueError:
            break
        if any(len(p) != 3 for p in xyz):
            break
        out.append(([l.split()[0] for l in block], xyz))
        i += n + 2
    return out, len(lines) - i


def echo_value(head, label):
    """the values ORCA printed for a settings line 'label .... value' (every time it printed it)"""
    vals = []
    for line in head:
        if line.strip().startswith(label) and "...." in line:
            vals.append(line.split("....", 1)[1].strip())
    return vals


def end_points(head):
    got, who = {}, None
    for line in head:
        s = line.strip()
        if s in ("Reactant:", "Product:"):
            who = s[:-1]
            got[who] = {}
            continue
        if who and "...." in s:
            key, val = [p.strip() for p in s.split("....", 1)]
            if key in ("E", "RMS(F)", "MAX(|F|)") and key not in got[who]:
                try:
                    got[who][key] = float(val.split()[0])
                except ValueError:
                    pass
            if len(got[who]) == 3:
                who = None
    return got


def yn(flag):
    return "yes" if flag else "NO"


def main():
    if len(sys.argv) != 3:
        stop("usage: cs6_d62q_firstjob.py <results repository>/phase2.2/cs_stage6 <snapshot folder>")
    S6, SNAP = sys.argv[1], sys.argv[2]
    if sha_of(os.path.join(S6, R2C1)) != PIN_R2C1 or sha_of(os.path.join(S6, NOTE13)) != PIN_NOTE13 \
            or sha_of(os.path.join(S6, NOTE14)) != PIN_NOTE14 \
            or sha_of(os.path.join(S6, "d62q", "INPUT_CHECKSUMS.sha256")) != PIN_INPUTS:
        stop("the result of 2c's first part, NOTE 13, NOTE 14 or the inputs of d62q are not the committed ones")
    with open(os.path.join(S6, R2C1)) as f:
        r2c1 = norm(f.read())
    for who in ("Reactant", "Product"):
        for passage in (REST[who][1], REST[who][3]):
            if passage not in r2c1:
                stop("the committed result of 2c's first part does not hold: " + passage)
    if REST_CASES not in r2c1:
        stop("the committed result of 2c's first part does not hold the committed cases at rest")
    band = os.path.join(S6, "d62q", "Q_n%s_band" % TAG)
    el_s, start = one_xyz(os.path.join(band, "start.xyz"))
    el_e, end = one_xyz(os.path.join(band, "end.xyz"))
    with open(os.path.join(S6, "d62f", "charges", "n%s.pc" % TAG)) as f:
        pc = f.read().splitlines()
    places = [tuple(float(v) for v in l.split()[1:4]) for l in pc[1:1 + NSPH]]
    charges = [float(l.split()[0]) for l in pc[1:1 + NSPH]]
    if len(start) != 24 + NSPH or len(end) != 24 + NSPH or el_s != el_e or len(places) != NSPH:
        stop("the committed ends of the band do not hold 24 atoms and %d spheres" % NSPH)
    with open(os.path.join(SNAP, "job.out.head"), errors="replace") as f:
        head = f.read().splitlines()
    with open(os.path.join(SNAP, "ROUNDS.txt")) as f:
        rounds = int(f.read().split()[0])
    started = any(l.strip().startswith("Starting iterations") for l in head)

    say("STAGE 6 - DIAGNOSTIC 62 - ROUND 3, PART 2c, THE BANDS - THE FIRST-JOB CHECK OF THE FIRST BAND, SECOND SET OF INPUTS (Q_n06_band)")
    say("=" * 100)
    say()
    say("Made by cs6_d62q_firstjob.py under STAGE6_DIAGNOSTIC62_20261130.txt (section 2; section 3, 2c) and")
    say("STAGE6_DIAGNOSTIC62_NOTE13_20261222.txt (section 4, K1 to K3), whose rules STAGE6_DIAGNOSTIC62_NOTE14_20261223.txt")
    say("keeps unchanged for this second set of inputs (d62q); both were committed before this band was submitted. The")
    say("first set's check read NOT PASSED (STAGE6_DIAGNOSTIC62_NOTE13_FIRSTJOB_RESULT_20261222.txt). This one is made on")
    say("what the band had written while it ran: its output down to ORCA's line")
    say("\"Starting iterations:\", its starting path and its path so far. No energy of a geometry of the band is read")
    say("(NOTE 13, section 5, 3). The output had printed %d round(s) when the snapshot was taken." % rounds)
    for name in ("job.out.head", "initial_path.xyz", "MEP.xyz", "ROUNDS.txt"):
        p = os.path.join(SNAP, name)
        say("   %-17s %s" % (name, ("sha256 " + sha_of(p)) if os.path.exists(p) else "not in the snapshot"))
    say()
    if not started or rounds < 1:
        say("THE BAND HAD NOT PRINTED ITS FIRST ROUND. The check is not made. FIRST-JOB CHECK: NOT MADE")
        print("\n".join(OUT))
        return

    # ---- what ORCA printed of its settings
    say("ORCA'S OWN LINES (its words, as printed):")
    for label in ("Number of intermediate images", "Generation of initial path", "Minimization of RMSD: Rotation",
                  "Minimization of RMSD: Translation type", "Center fixed to origin", "Remove external force",
                  "Remove global transl. and rot.", "Constrained atoms"):
        vals = echo_value(head, label)
        say("   %-40s %s" % (label, "; ".join(sorted(set(v[:60] for v in vals))) if vals else "(not printed)"))
    for line in head:
        if "Displacement along initial path" in line:
            say("   " + norm(line).strip())
    warn = sorted(set(norm(l).strip() for l in head if re.search(r"warning", l, re.I) and len(norm(l).strip()) > 12))
    say("   lines that hold the word warning: " + (" | ".join(w[:110] for w in warn) if warn else "none"))
    say()

    # ---- K1
    say("K1  THE SPHERES HAVE NOT MOVED (every geometry ORCA has written that holds them; D56's places; limit %.1e A)"
        % TOL_SPHERE)
    k1, seen = True, 0
    for name in ("initial_path.xyz", "MEP.xyz"):
        p = os.path.join(SNAP, name)
        if not os.path.exists(p):
            say("   %s: not in the snapshot" % name)
            continue
        fr, left = frames(p)
        full = [g for g in fr if len(g[1]) == 24 + NSPH]
        if not full:
            say("   %s: %d geometries, none holds the %d spheres" % (name, len(fr), NSPH))
            continue
        worst = max(dist(g[1][24 + k], places[k]) for g in full for k in range(NSPH))
        seen += len(full)
        k1 = k1 and worst <= TOL_SPHERE
        say("   %s: %d complete geometries of %d atoms%s; the sphere furthest from its place: %.1e A"
            % (name, len(full), 24 + NSPH, (" (%d line(s) of a geometry still being written, left out)" % left) if left
               else "", worst))
    if seen == 0:
        k1 = False
        say("   no geometry in the snapshot holds the spheres: not shown")
    say("   K1: %s" % ("HOLDS" if k1 else "DOES NOT HOLD"))
    say()

    # ---- K2
    say("K2  THE ENDS ARE AT REST")
    say("   (a) section 4, item b's printed numbers, as the first part of 2c has them committed:")
    k2a = True
    for who in ("Reactant", "Product"):
        say("       %s: %s" % (REST[who][0], REST[who][1]))
        k2a = k2a and REST[who][2] <= REST_MAX
    say("       beside the committed cases: %s. Each is no more than the largest committed case at rest: %s"
        % (REST_CASES, yn(k2a)))
    say("   (b) what ORCA printed for its two end points in the band's own output (limits: energy within %.1e Eh of the"
        % TOL_E)
    say("       end's own last energy through QMMM; MAX(|F|) no more than %.1e Eh/Bohr):" % TOL_F)
    ends = end_points(head)
    k2b = True
    for who in ("Reactant", "Product"):
        g = ends.get(who, {})
        if len(g) != 3:
            k2b = False
            say("       %s: ORCA's three lines were not found" % who)
            continue
        de = g["E"] - E_END[who]
        ok = abs(de) <= TOL_E and g["MAX(|F|)"] <= TOL_F
        k2b = k2b and ok
        say("       %-9s E %.6f Eh (the end's own last %.12f; difference %+.2e Eh: %s); RMS(F) %.6f; MAX(|F|) %.6f Eh/Bohr"
            " (%s)" % (who + ":", g["E"], E_END[who], de, "within" if abs(de) <= TOL_E else "OUTSIDE", g["RMS(F)"],
                       g["MAX(|F|)"], "within" if g["MAX(|F|)"] <= TOL_F else "OVER"))
        if abs(de) > TOL_E:
            say("                 the difference is %+.4f kcal/mol" % (de * 627.5094740631))
    k2 = k2a and k2b
    say("   K2: %s" % ("HOLDS" if k2 else "DOES NOT HOLD"))
    say()

    # ---- K3
    say("K3  WHOLE-BODY MOTION HAS NOT BEEN TAKEN OUT")
    say("   (a) ORCA's own lines:")
    k3a = True
    for label, want in LINES_K3:
        vals = sorted(set(echo_value(head, label)))
        ok = bool(vals) and all(v == want for v in vals)
        k3a = k3a and ok
        say("       \"%s .... %s\": %s (printed: %s)" % (label, want, yn(ok), "; ".join(vals) if vals else "nothing"))
    tr = sorted(set(echo_value(head, "Minimization of RMSD: Translation type")))
    say("       \"Minimization of RMSD: Translation type\" is printed as: %s. It is not a condition by its word (NOTE 13)."
        % ("; ".join(tr) if tr else "nothing"))
    say("   (b) the first and the last geometry of the starting path against the committed ends as they lie (limit"
        " %.1e A):" % TOL_PLACE)
    k3b = False
    p = os.path.join(SNAP, "initial_path.xyz")
    path = frames(p)[0] if os.path.exists(p) else []
    if len(path) >= 2:
        k3b = True
        for label, g, ref in (("first", path[0], start), ("last", path[-1], end)):
            xyz = g[1][:24]
            dev = [dist(a, b) for a, b in zip(xyz, ref[:24])]
            ca, cb = centroid(xyz), centroid(ref[:24])
            sh = (ca[0] - cb[0], ca[1] - cb[1], ca[2] - cb[2])
            moved = [(a[0] - sh[0], a[1] - sh[1], a[2] - sh[2]) for a in xyz]
            dev2 = max(dist(a, b) for a, b in zip(moved, ref[:24]))
            dd = max(abs(dist(xyz[i], xyz[j]) - dist(ref[i], ref[j])) for i in range(24) for j in range(i))
            ok = max(dev) <= TOL_PLACE
            k3b = k3b and ok
            say("       the %s geometry against the committed %s end: the atom furthest from its place %.6f A (%s%d): %s"
                % (label, "reactant" if label == "first" else "product", max(dev), el_s[dev.index(max(dev))],
                   dev.index(max(dev)), "in place" if ok else "NOT IN PLACE"))
            say("           its centroid lies %.6f A from the committed end's (%+.4f, %+.4f, %+.4f); with that shift"
                " taken off, the atom" % (dist(ca, cb), sh[0], sh[1], sh[2]))
            say("           furthest from its place is %.6f A; the largest change of a distance between two of its"
                " atoms is %.6f A." % (dev2, dd))
    else:
        say("       the starting path is not in the snapshot with two geometries or more: not shown")
    k3 = k3a and k3b
    say("   K3: %s" % ("HOLDS" if k3 else "DOES NOT HOLD"))
    say()

    # ---- beside
    say("PRINTED BESIDE, DECIDING NOTHING: the geometries of the starting path (distances only)")
    if path:
        c0 = centroid(start[:24])
        bonds = [(i, j) for i in range(24) for j in range(i)
                 if dist(start[i], start[j]) < (1.25 if "H" in (el_s[i], el_s[j]) else 1.75)]
        say("   the committed ends' centroids lie %.3f A apart; %d bonds are counted at the reactant end (two atoms"
            " under 1.75 A, or 1.25 A where one is a hydrogen)" % (dist(c0, centroid(end[:24])), len(bonds)))
        for k, g in enumerate(path):
            xyz = g[1][:24]
            short = min((dist(xyz[i], xyz[j]), i, j) for i in range(24) for j in range(i))
            ch = max((abs(dist(xyz[i], xyz[j]) - dist(start[i], start[j])), i, j) for i, j in bonds)
            sign = dist(xyz[ch[1]], xyz[ch[2]]) - dist(start[ch[1]], start[ch[2]])
            if len(g[1]) == 24 + NSPH:
                near = min((dist(a, g[1][24 + s]), i, s) for i, a in enumerate(xyz) for s in range(NSPH))
                nt = "nearest sphere %.3f A (%s%d; %+.2f e)" % (near[0], el_s[near[1]], near[1], charges[near[2]])
            else:
                nt = "the spheres are not in this file"
            say("   geometry %2d: centroid %.3f A from the reactant end's; shortest distance %.3f A (%s%d-%s%d); the bond"
                " that changed most %s%d-%s%d by %+.3f A; %s"
                % (k + 1, dist(centroid(xyz), c0), short[0], el_s[short[1]], short[1], el_s[short[2]], short[2],
                   el_s[ch[1]], ch[1], el_s[ch[2]], ch[2], sign, nt))
    say()
    word = "PASSED" if (k1 and k2 and k3) else "NOT PASSED"
    say("K1 %s. K2 %s. K3 %s." % tuple("HOLDS" if k else "DOES NOT HOLD" for k in (k1, k2, k3)))
    say("FIRST-JOB CHECK: " + word)
    if word == "PASSED":
        say("The other two bands may be submitted (NOTE 13, section 4), after this result is committed.")
    else:
        say("No other band is submitted. The text, section 2: \"If it cannot, that is reported and no path is formed.\" What")
        say("is done with the first band is Jessica's decision, by a dated note (NOTE 13, section 4).")
    say("This is not a reading of a band: no barrier and no lowering is formed here. By R62.13 nothing here is quoted as")
    say("a result on a design.")
    print("\n".join(OUT))


if __name__ == "__main__":
    main()
