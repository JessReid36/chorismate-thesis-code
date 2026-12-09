#!/usr/bin/env python3
"""cs6_d62_prepare3.py - forms the inputs of ROUND 3 of STAGE 6, DIAGNOSTIC 62, parts 2a and 2b (the folders d62g/ and
d62k/): each design's charges on the held control's own TS and R_IRC, nothing moving (2a), and each design's held chain,
its TS search begun from the held control's TS (2b). STAGE6_DIAGNOSTIC62_20261130.txt, section 3; its AMENDMENT 1
(A1.2, A1.5) and AMENDMENT 2. Described in STAGE6_DIAGNOSTIC62_NOTE9_20261209.txt. Part 2c is not formed here.

   python3 cs6_d62_prepare3.py <results repository>/phase2.2/cs_stage6 <empty output folder>
   build(S6, designs=DESIGNS) -> {path relative to the output folder, beginning d62g/ or d62k/: text}

Python 3.6, standard library, deterministic. It forms no number: every geometry, sphere, charge and protocol line is
taken from a committed file, and a design is named by its tag and D56's name alone (the text, section 11).

THE CONTROL'S STRUCTURES (AMENDMENT 1, A1.5): the held control's TS is d62t/Ht_ts and its R_IRC is d62h/Hm_rirc. Of each
the 24 atoms of the last geometry are taken, line for line as ORCA wrote them; the control's own sphere of no charge is
left out and the design's spheres follow, where D56 has them.

d62g (2a), for each design and each of the two structures x (ts, rirc):
   G_<tag>_<x>           the gradient through QMMM with the spheres at the working level: job.inp is the committed
                         d62/A_<tag>_TS/job.inp (the form of 1a) with "EnGrad" added to its first line; combined.xyz
                         is the 24 atoms and the spheres; site.ORCAFF.prms is 1a's
   G_<tag>_<x>/sp_<f>    the four single points with the charges (the text, section 2): D56's committed inputs for the
                         dianion and the monoanion at both levels (f = sv_di, sv_mo, tz_di, tz_mo), with substrate.xyz
                         (the 24 atoms) and pc.pc (D56's charge file), laid out as cs6_d62_stage4.py lays out a step's
   one job for each design (GN03, GN06, GN10): the two gradients, then the eight single points; d62/job_SP1.pbs with
   the job's name, log, folder, wall time and runs exchanged. A run that fails does not stop the others.

d62k (2b), for each design, the chain of 1e in the held arm, each input a committed one, unchanged:
   H_<tag>_ts            d62t/Ht_ts/job.inp (OptTS, "Convergence tight", the Hessian computed anew at the start);
                         start.xyz is the 24 atoms of d62t/Ht_ts/job.xyz, then the design's spheres
   H_<tag>_tsfreq        d62/H_tsfreq/job.inp
   H_<tag>_irc           d62/H_irc/job.inp
   H_<tag>_rirc, _pirc   d62t/Ht_pirc/job.inp (TightOpt in Cartesians; it is d62h/Hm_rirc/job.inp byte for byte)
   H_<tag>_rircfreq      d62/H_rircfreq/job.inp
   every step            the design's site.ORCAFF.prms (1a's)
   single points         after the TS search and after each end, six (the text, section 2), as round 2 had them:
                         sp_templates/ and charges/ are d62r's committed files, byte for byte
   five jobs for each design, as round 1 sent a chain: KT (the TS search and its single points), KF (its frequencies,
   then the IRC), KR (the reactant end and its single points), KQ (the frequencies at R_IRC), KP (the product end and
   its single points); KF waits on KT, KR and KP on KF, KQ on KR ("afterok"). The job scripts are d62's job_HRI.pbs
   with the job's name, log, folder, in-job program and steps exchanged. The in-job program is the committed
   cs6_d62_stage4.py, read from beside this file and required to be the one pinned here; it is not changed.

Every committed file read is first checked: the lists INPUT_CHECKSUMS.sha256 of d62, d62t, d62h, d62r and d56 and the
lists OUTPUTS.sha256 of d62t and d62h are the committed ones by their sha256, pinned here; each input against its
list; each last geometry against its list and against the sha256 its in-job record holds, and that record must say
PASS. The two committed results this round stands on are read for their own words: the control's TS holds, and each
design's held reactant of round 2 passed (2b is formed "for each design whose held reactant PASSED").
"""
import hashlib, os, sys

NOTE = "STAGE6_DIAGNOSTIC62_NOTE9_20261209.txt"
DIR_A, DIR_B = "d62g", "d62k"
STAGE4 = "cs6_d62_stage4.py"
PIN_STAGE4 = "e806d24eb7c436738e602686c509a2fc687051edc558795e111bc63038e30275"
PINS = {   # the committed lists, by sha256
    "d62/INPUT_CHECKSUMS.sha256": "32726d179bcee8fdf841bab5007cd44d72d2a1f5fc3677ad571d2334ef968d30",
    "d62t/INPUT_CHECKSUMS.sha256": "76abf977e3a71e43811042647ca135e40e6d91258764c2a29f85d0080f59086f",
    "d62t/OUTPUTS.sha256": "62b0d413de27cbc85f0e3e92d2ead2b5e81e31a261bd66bbf02c13b21e7c31d1",
    "d62h/INPUT_CHECKSUMS.sha256": "160faef6be82af117322d607942ad1b91aee404f7900b3437e761cf1c552a0e9",
    "d62h/OUTPUTS.sha256": "8d971f7d5ed715446b12db47d85edddb41e97064b5b16c578d9bb900fb88926e",
    "d62r/INPUT_CHECKSUMS.sha256": "abfdd752982ffe79ff3791b6fa78234c10ee45cc6f18123b49ed2a8d21a3ccfe",
    "d56/INPUT_CHECKSUMS.sha256": "b97902e8b0d1ec01495f2517d80d26a43fd61612cd68623e49a915a130d223cd",
}
RESULT_T = ("STAGE6_DIAGNOSTIC62_AMENDMENT1_CONTROL_RESULT_20261208.txt", "f62fa4c5907d4a9c658a2c77978e70b348960b1e7163d9d3bb5df11fc3dfc772")
RESULT_2 = ("STAGE6_DIAGNOSTIC62_ROUND2_RESULT_20261209.txt", "1428e4404143c9734aa824f550e9d23dc611b6a7428c037de3a8d9b3ac97351a")
W_HPC = "/home/18660916/system_development/phase2.2/cs_stage6"
NSUB = 24
DESIGNS = (("n03", "S_n03_k1"), ("n06", "S_n06_k1"), ("n10", "S_n10_k1"))       # tag, D56's name
CONTROL = (("ts", "d62t", "Ht_ts", "neither"), ("rirc", "d62h", "Hm_rirc", "reactant"))   # x, folder, step, what its record calls it
SP_CHARGED = ("sv_di", "sv_mo", "tz_di", "tz_mo")
SP_ALL = ("q_sv_di", "q_sv_mo", "q_tz_di", "q_tz_mo", "sv_ctl", "tz_ctl")
CAP = {"grad": 3000, "sv": 3000, "tz": 7200}                                    # s, for one run of d62g
WALL_A = "24:00:00"
# the chain of one design: step's ending, kind, where it starts, single points, job letter
CHAIN = (("ts", "ts", "-", "yes", "T"), ("tsfreq", "freq", "ts", "no", "F"), ("irc", "irc", "tsfreq", "no", "F"),
         ("rirc", "min", "irc:R", "yes", "R"), ("rircfreq", "freq", "rirc", "no", "Q"), ("pirc", "min", "irc:P", "yes", "P"))
WAITS = (("T", "-"), ("F", "T"), ("R", "F"), ("Q", "R"), ("P", "F"))             # a job's letter, the letter it waits on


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


def sums(text):
    return dict((l.split(None, 1)[1], l.split()[0]) for l in text.split("\n") if l.strip())


def read_pc(text):
    L = [l.split() for l in text.split("\n") if l.strip()]
    n = int(L[0][0])
    assert len(L) == n + 1 and all(len(r) == 4 for r in L[1:]), "a charge file is not in D56's form"
    return [(float(r[0]), (float(r[1]), float(r[2]), float(r[3]))) for r in L[1:]]


def sphere_line(p):
    return "N%17.8f%15.8f%15.8f" % p               # as cs6_d62_prepare.py wrote the spheres of 1a


def dist(a, b):
    return ((a[0] - b[0]) ** 2 + (a[1] - b[1]) ** 2 + (a[2] - b[2]) ** 2) ** 0.5


def job_name(J):
    n = "cm62%s_%s" % (J[0].lower(), J[1:].lower())
    assert len(n) <= 10, n
    return n


def build(S6, designs=DESIGNS, facts=None):
    lists = {}
    for rel, pin in sorted(PINS.items()):
        t = rd(os.path.join(S6, rel))
        assert sha_b(t.encode()) == pin, "%s is not the committed list this program was written for" % rel
        lists[rel] = sums(t)

    def committed(folder, rel):
        t = rd(os.path.join(S6, folder, rel))
        assert lists[folder + "/INPUT_CHECKSUMS.sha256"].get(rel) == sha_b(t.encode()), "%s/%s is not the committed input (INPUT_CHECKSUMS.sha256)" % (folder, rel)
        return t

    def last_atoms(folder, step, called):
        """the 24 atom lines of the control's structure, as ORCA wrote them"""
        t = rd(os.path.join(S6, folder, step, "job.xyz"))
        assert lists[folder + "/OUTPUTS.sha256"].get(step + "/job.xyz") == sha_b(t.encode()), "%s/%s/job.xyz is not the collected output (OUTPUTS.sha256)" % (folder, step)
        r = record(os.path.join(S6, folder, step, "STAGE_RESULT.txt"))
        assert r.get("status") == "PASS" and r.get("xyz_sha256") == sha_b(t.encode()), "%s/%s/job.xyz is not the geometry its in-job record holds, or that record does not say PASS" % (folder, step)
        assert r.get("substrate") == called, "the in-job record of %s/%s does not call its substrate %s" % (folder, step, called)
        L = t.split("\n")
        assert int(L[0].split()[0]) == NSUB + 1 and len(L) >= 2 + NSUB + 1, "%s/%s/job.xyz does not hold the 24 atoms and the control's one sphere" % (folder, step)
        A = L[2:2 + NSUB]
        assert all(len(a.split()) == 4 for a in A) and L[2 + NSUB].split()[0] == "N"
        return A

    # the two committed results this round stands on, in their own words
    for (name, pin), words in ((RESULT_T, ("T1 and T2 on Ht_ts: THE TS HOLDS",)),
                               (RESULT_2, tuple("H_%s_R0 PASSED" % tag for tag, _ in designs))):
        t = rd(os.path.join(S6, name))
        assert sha_b(t.encode()) == pin, "%s is not the committed result this program was written for" % name
        flat = " ".join(t.split())
        for w in words:
            assert w in flat, "%s does not say: %s" % (name, w)

    here = os.path.dirname(os.path.abspath(__file__))
    stage4 = rd(os.path.join(here, STAGE4))
    assert sha_b(stage4.encode()) == PIN_STAGE4, "%s beside this program is not the committed in-job program this program was written for" % STAGE4
    assert committed("d62r", STAGE4) == stage4

    # the forms, each a committed input
    grad_inp = once(committed("d62", "A_%s_TS/job.inp" % designs[0][0]), "RIJCOSX TightSCF QMMM\n", "RIJCOSX TightSCF QMMM EnGrad\n")
    assert grad_inp.split("\n")[0] == "! CAM-B3LYP D3BJ def2-SVPD def2/J RIJCOSX TightSCF QMMM EnGrad" and "* xyzfile -2 1 combined.xyz" in grad_inp
    end_inp = committed("d62t", "Ht_pirc/job.inp")
    assert end_inp == committed("d62h", "Hm_rirc/job.inp") and end_inp == committed("d62r", "H_%s_R0/job.inp" % designs[0][0])
    assert "QMMM TightOpt\n" in end_inp and "coordsys cartesian" in end_inp
    freq_inp = committed("d62", "H_tsfreq/job.inp")
    assert freq_inp == committed("d62", "H_rircfreq/job.inp") and freq_inp == committed("d62t", "Ht_tsfreq/job.inp")
    FORM = {"ts": committed("d62t", "Ht_ts/job.inp"), "tsfreq": freq_inp, "irc": committed("d62", "H_irc/job.inp"),
            "rirc": end_inp, "rircfreq": freq_inp, "pirc": end_inp}
    assert "QMMM OptTS\n" in FORM["ts"] and "  Convergence tight\n" in FORM["ts"] and "  Calc_Hess true\n" in FORM["ts"]
    moving = [l for l in end_inp.split("\n") if l.startswith("  ActiveAtoms ")]
    assert len(moving) == 1
    for f in list(FORM.values()) + [grad_inp]:
        assert moving[0] + "\n  OptRegion_FixedAtoms {4 15 23} end\n" in f, "a form does not name the 21 moving atoms and the three anchors as the held control's does"
    for f in FORM.values():
        assert f.rstrip("\n").split("\n")[-1] == "* xyzfile -2 1 start.xyz"
    templates = dict((tn, committed("d62r", "sp_templates/%s.inp" % tn)) for tn in SP_ALL)
    for tn in SP_ALL:
        assert ('%pointcharges "pc.pc"\n' in templates[tn]) == tn.startswith("q_")
        assert templates[tn].rstrip("\n").split("\n")[-1] in ("* xyzfile -2 1 substrate.xyz", "* xyzfile -1 2 substrate.xyz")
    job_sp1, job_hri = committed("d62", "job_SP1.pbs"), committed("d62", "job_HRI.pbs")

    atoms = dict((x, last_atoms(folder, step, called)) for x, folder, step, called in CONTROL)
    A, B = {}, {}
    steps, jobs_a, jobs_b, runs = [], [], [], []
    for tag, name in designs:
        pc_t = committed("d56", "SV_%s_di_R/pc.pc" % name)
        for run in ("SV_%s_mo_R", "TZ_%s_di_R", "TZ_%s_mo_R", "SV_%s_di_TS"):
            assert committed("d56", (run % name) + "/pc.pc") == pc_t, "D56's charge files of %s are not one text" % name
        assert committed("d62r", "charges/%s.pc" % tag) == pc_t, "round 2's charge file of %s is not D56's" % tag
        pc = read_pc(pc_t)
        comb = committed("d62", "A_%s_R/combined.xyz" % tag).rstrip("\n").split("\n")
        assert int(comb[0].split()[0]) == NSUB + len(pc), "d62/A_%s_R/combined.xyz does not hold 24 atoms and D56's %d spheres" % (tag, len(pc))
        sph = comb[2 + NSUB:]
        assert sph == [sphere_line(p) for q, p in pc], "the spheres of d62/A_%s_R are not where D56's pc.pc has them" % tag
        assert committed("d62", "A_%s_TS/combined.xyz" % tag).rstrip("\n").split("\n")[2 + NSUB:] == sph
        prms = committed("d62", "A_%s_R/site.ORCAFF.prms" % tag)
        assert committed("d62", "A_%s_TS/site.ORCAFF.prms" % tag) == prms and committed("d62r", "H_%s_R0/site.ORCAFF.prms" % tag) == prms
        L = prms.split("\n")
        i = L.index("$atoms")
        rows = L[i + 2:i + 2 + int(L[i + 1].split()[0])]
        assert len(rows) == NSUB + len(pc) and all(abs(float(r.split()[2]) - q) < 1e-9 for r, (q, p) in zip(rows[NSUB:], pc)), "the charges of d62/A_%s_R/site.ORCAFF.prms are not D56's" % tag
        for other in ("A_%s_R/job.inp" % tag, "A_%s_TS/job.inp" % tag):
            assert once(committed("d62", other), "RIJCOSX TightSCF QMMM\n", "RIJCOSX TightSCF QMMM EnGrad\n") == grad_inp, "d62/%s is not the one form of 1a" % other
        if facts is not None:
            for x, folder, step, called in CONTROL:
                X = [tuple(float(v) for v in a.split()[1:4]) for a in atoms[x]]
                near = min((dist(p, xx), "%s%d" % (atoms[x][k].split()[0], k), q) for q, p in pc for k, xx in enumerate(X))
                facts.append((tag, name, len(pc), "%s/%s" % (folder, step), near))

        # 2a: the two gradients and the eight single points with the charges
        J = "GN%s" % tag[1:]
        mine = []
        for x, folder, step, called in CONTROL:
            g = "G_%s_%s" % (tag, x)
            A[g + "/job.inp"] = grad_inp
            A[g + "/site.ORCAFF.prms"] = prms
            A[g + "/combined.xyz"] = "%d\n%s (%s): the 24 atoms of %s/%s/job.xyz as ORCA wrote them, then the %d spheres of %s where D56 has them\n" % (
                NSUB + len(pc), g, NOTE, folder, step, len(pc), name) + "".join("%s\n" % a for a in atoms[x]) + "".join("%s\n" % s for s in sph)
            mine.append((g, CAP["grad"], name, "%s/%s" % (folder, step), "2a: the gradient through QMMM with the design's spheres (the form of 1a with EnGrad)"))
        for x, folder, step, called in CONTROL:
            g = "G_%s_%s" % (tag, x)
            for f in SP_CHARGED:
                d = "%s/sp_%s" % (g, f)
                A[d + "/job.inp"] = templates["q_" + f]
                A[d + "/substrate.xyz"] = "%d\n%s: the 24 atoms of %s/%s/job.xyz, lines as ORCA wrote them\n" % (NSUB, g, folder, step) + "".join("%s\n" % a for a in atoms[x])
                A[d + "/pc.pc"] = pc_t
                mine.append((d, CAP[f[:2]], name, "%s/%s" % (folder, step), "2a: D56's %s form at %s, with the charges" % (f.split("_")[1], "def2-SVPD" if f[:2] == "sv" else "def2-TZVPD")))
        runs += [(r[0], J) + r[1:] for r in mine]
        jobs_a.append((J, mine))

        # 2b: the chain
        B["charges/%s.pc" % tag] = pc_t
        for ending, kind, src, sp, letter in CHAIN:
            s = "H_%s_%s" % (tag, ending)
            B[s + "/job.inp"] = FORM[ending]
            B[s + "/site.ORCAFF.prms"] = prms
            if src == "-":
                B[s + "/start.xyz"] = "%d\n%s start (%s): the 24 atoms of d62t/Ht_ts/job.xyz as ORCA wrote them, then the %d spheres of %s where D56 has them\n" % (
                    NSUB + len(pc), s, NOTE, len(pc), name) + "".join("%s\n" % a for a in atoms["ts"]) + "".join("%s\n" % x for x in sph)
            steps.append((s, "held", kind, "-" if src == "-" else "H_%s_%s" % (tag, src), sp, "K%s%s" % (letter, tag[1:]), tag))
        for letter, waits in WAITS:
            J = "K%s%s" % (letter, tag[1:])
            mine = [(s[0], s[4]) for s in steps if s[5] == J]
            jobs_b.append((J, "-" if waits == "-" else "K%s%s" % (waits, tag[1:]), mine))

    # d62g: the list of runs, the jobs, the submission
    A["RUNS.tsv"] = "run\tjob\tcap_s\tdesign\tstructure\tform\n" + "".join("%s\t%s\t%d\t%s\t%s\t%s\n" % r for r in runs)
    for J, mine in jobs_a:
        t = once(job_sp1, "#PBS -N cm62_sp1\n", "#PBS -N %s\n" % job_name(J))
        t = once(t, "#PBS -l walltime=06:00:00\n", "#PBS -l walltime=%s\n" % WALL_A)
        t = once(t, "/d62/job_SP1.pbs.out\n", "/%s/job_%s.pbs.out\n" % (DIR_A, J))
        t = once(t, "# Stage 6 DIAGNOSTIC 62, round 1 (STAGE6_DIAGNOSTIC62_20261130.txt, section 3). Job SP1. It makes 6 single points in the order below (name, cap in s); one that fails does not stop the others.",
                 "# Stage 6 DIAGNOSTIC 62, round 3 (STAGE6_DIAGNOSTIC62_20261130.txt, section 3, 2a; %s). Job %s. It makes 2 gradients and 8 single points in the order below (name, cap in s); one that fails does not stop the others." % (NOTE, J))
        t = once(t, "W=%s/d62\n" % W_HPC, "W=%s/%s\n" % (W_HPC, DIR_A))
        t = once(t, ".running_SP1", ".running_%s" % J, 3)
        t = once(t, 'echo "job=SP1 ', 'echo "job=%s ' % J)
        old = "".join("run A_%s_%s 3000\n" % (tg, st) for tg in ("n03", "n06", "n10") for st in ("R", "TS"))
        t = once(t, old, "".join("run %s %d\n" % (r[0], r[1]) for r in mine))
        t = once(t, "for r in A_n03_R A_n03_TS A_n06_R A_n06_TS A_n10_R A_n10_TS; do", "for r in %s; do" % " ".join(r[0] for r in mine))
        t = once(t, 'echo "finished: $n of 6"\n', 'echo "finished: $n of %d"\n' % len(mine))
        assert "SP1" not in t and "/d62/" not in t and "A_n" not in t and len(mine) == 10
        A["job_%s.pbs" % J] = t
    A["submit.sh"] = SUBMIT % dict(part="2a", note=NOTE, w=W_HPC, dir=DIR_A, n=len(jobs_a), jobs=" ".join(j[0] for j in jobs_a),
                                   how="None waits on another.", subs="".join("sub %s -\n" % j[0] for j in jobs_a))
    A["INPUT_CHECKSUMS.sha256"] = "".join("%s  %s\n" % (sha_b(A[p].encode()), p) for p in sorted(A))

    # d62k: the templates, the steps, the in-job program, the jobs, the submission
    for tn in SP_ALL:
        B["sp_templates/%s.inp" % tn] = templates[tn]
    B["STEPS.tsv"] = "step\tarm\tkind\tfrom\tsingle_points\tjob\tdesign\n" + "".join("\t".join(s) + "\n" for s in steps)
    B[STAGE4] = stage4
    for J, waits, mine in jobs_b:
        lines = "".join("step %s\n" % s + ("points %s\n" % s if sp == "yes" else "") for s, sp in mine)
        said = ", ".join(s + (" and its six single points" if sp == "yes" else "") for s, sp in mine)
        t = once(job_hri, "#PBS -N cm62h_ri\n", "#PBS -N %s\n" % job_name(J))
        t = once(t, "/d62/job_HRI.pbs.out\n", "/%s/job_%s.pbs.out\n" % (DIR_B, J))
        t = once(t, "# Stage 6 DIAGNOSTIC 62, round 1 (STAGE6_DIAGNOSTIC62_20261130.txt, section 3). Job HRI. Its steps, in order: H_rirc.",
                 "# Stage 6 DIAGNOSTIC 62, round 3 (STAGE6_DIAGNOSTIC62_20261130.txt, section 3, 2b; %s). Job %s. Its steps, in order: %s." % (NOTE, J, said))
        t = once(t, "W=%s/d62\n" % W_HPC, "W=%s/%s\n" % (W_HPC, DIR_B))
        t = once(t, ".running_HRI", ".running_%s" % J, 3)
        t = once(t, 'echo "job=HRI ', 'echo "job=%s ' % J)
        t = once(t, '"$W/cs6_d62_stage.py"', '"$W/%s"' % STAGE4)
        t = once(t, "the four single points on its last geometry", "the single points on its last geometry")
        t = once(t, 'step H_rirc\npoints H_rirc\nquit "every step of HRI passed" 0\n', lines + 'quit "every step of %s passed" 0\n' % J)
        assert "HRI" not in t and "/d62/" not in t and "H_rirc" not in t
        B["job_%s.pbs" % J] = t
    B["submit.sh"] = SUBMIT % dict(part="2b", note=NOTE, w=W_HPC, dir=DIR_B, n=len(jobs_b), jobs=" ".join(j[0] for j in jobs_b),
                                   how="In a design's chain KF waits on KT, KR and KP on KF, and KQ on KR (afterok), as round 1's submit.sh had its chains.",
                                   subs="".join("sub %s %s\n" % (j[0], j[1]) for j in jobs_b))
    B["INPUT_CHECKSUMS.sha256"] = "".join("%s  %s\n" % (sha_b(B[p].encode()), p) for p in sorted(B))

    F = dict(("%s/%s" % (DIR_A, p), A[p]) for p in A)
    F.update(("%s/%s" % (DIR_B, p), B[p]) for p in B)
    return F


SUBMIT = """#!/bin/bash
# submit.sh - submit the %(n)d jobs of round 3, part %(part)s, of DIAGNOSTIC 62 (%(dir)s; %(note)s), each once: %(jobs)s.
# Run on hpc1 by block K4. %(how)s A job that has a record is never submitted again; run again after a stop, it
# submits only what has no record.
set -u
cd %(w)s/%(dir)s || { echo "STOP: %(dir)s is not on hpc1"; exit 1; }
REC=%(w)s/%(dir)s_SUBMITTED.txt
sha256sum -c --quiet INPUT_CHECKSUMS.sha256 || { echo "STOP: an input of %(dir)s on hpc1 is not the committed one."; exit 1; }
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
%(subs)secho "submitted: $(grep -c . "$REC") of %(n)d"
"""


def main():
    if len(sys.argv) != 3:
        sys.exit("usage: python3 cs6_d62_prepare3.py <results repository>/phase2.2/cs_stage6 <empty output folder>")
    S6, out = sys.argv[1], sys.argv[2]
    if os.path.exists(out) and os.listdir(out):
        sys.exit("STOP: %s is not empty" % out)
    facts = []
    try:
        F = build(S6, facts=facts)
    except (AssertionError, OSError) as e:
        sys.exit("STOP: %s" % e)
    for p in sorted(F):
        q = os.path.join(out, p)
        os.makedirs(os.path.dirname(q) or ".", exist_ok=True)
        with open(q, "wb") as f:
            f.write(F[p].encode())
    for d in (DIR_A, DIR_B):
        print("formed %d files of %s in %s" % (sum(1 for p in F if p.startswith(d + "/")), d, os.path.join(out, d)))
    for tag, name, n, where, near in facts:
        print("%s (%s, %d spheres) at the last geometry of %s: the nearest sphere stands %.3f A from an atom (%s; its charge %+.2f e)" % (
            tag, name, n, where, near[0], near[1], near[2]))
    for d in (DIR_A, DIR_B):
        print("%s/INPUT_CHECKSUMS.sha256 sha256 %s" % (d, sha_b(F[d + "/INPUT_CHECKSUMS.sha256"].encode())))


if __name__ == "__main__":
    main()
