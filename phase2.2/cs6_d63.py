#!/usr/bin/env python3
"""cs6_d63.py - the reader of STAGE 6, DIAGNOSTIC 63, committed before any of its outputs exists.

The frozen path of frame 42436. It reads 116 single points (the substrate without charges and with
the charges of S_n03_k1, S_n06_k1 and S_n10_k1, at 28 geometries of the frame's committed IRC and at
its P) and D56's committed runs at R and at TS, and reports:
   R63.1  the runs;
   R63.2  the control along the path;
   R63.3  the three designs along the path, direct, with the path barrier and the path lowering
          beside D56's two-frame ddE. No line is drawn;
   R63.4  the first-order map along the path from the potentials, and its check against the direct
          energies: THE PATH MAP PASSES, FAILS or is NOT FORMED;
   R63.5  the sites along the path, by the committed floor rule. It changes no site.
It names no design a result and changes no word of D56.

usage (as cs6_d63_harvest.sh calls it):
   python3 cs6_d63.py --res <results repo> --code <code repo> --prereg <pre-registration>
                      --result <result document to write> --tsv <table of the runs to write>
The second table, d63_path.tsv, is written beside the first. If a gate fails it prints why and
writes nothing.
"""
import argparse, csv, hashlib, importlib.util, os, re, subprocess, sys
import numpy as np

PIN_PREREG = "26e346cf9354c71728dd6dd48d5abb9e10185e099f47b1fe43047e0512f4a494"
S6REL = "phase2.2/cs_stage6"
DIR = "d63"
PRE = "STAGE6_DIAGNOSTIC63_20261129.txt"
H2K = 627.5094740631            # kcal/mol per Eh, as cs6_d56.py
T_MAP = 0.25                    # the path map: relative tolerance (pre-registration, section 3)
W = 96
NSUB = 24
NSITE = 2626


def sha(p):
    with open(p, "rb") as f:
        return hashlib.sha256(f.read()).hexdigest()


def rd(p):
    with open(p, errors="replace") as f:
        return f.read()


def load(path, name):
    spec = importlib.util.spec_from_file_location(name, path)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def stop(why):
    print("THE READER STOPPED AT A GATE: " + why)
    print("Nothing was written.")
    sys.exit(1)


def echoed_input(text):
    out = []
    for l in text.split("\n"):
        if "****END OF INPUT****" in l:
            break
        m = re.match(r"^\|\s*\d+>( (.*))?$", l)
        if m:
            out.append((m.group(2) or "").rstrip())
    return out


def strip(L):
    L = [x.rstrip() for x in L]
    return L[:max([i + 1 for i, x in enumerate(L) if x.strip()] or [0])]


def final_energy(t):
    E = re.findall(r"FINAL SINGLE POINT ENERGY\s+(-?\d+\.\d+)", t)
    return float(E[-1]) if E else None


def atoms(text):
    return np.array([[float(v) for v in l.split()[1:4]] for l in text.split("\n")[2:2 + NSUB]])


def measure(m, d):
    """D58's two numbers for a map against direct values: relative RMS, and the relative difference of the largest"""
    m, d = np.asarray(m, float), np.asarray(d, float)
    return float(np.sqrt(((m - d) ** 2).mean()) / np.sqrt((d ** 2).mean())), float(abs(np.abs(m).max() - np.abs(d).max()) / np.abs(d).max())


def main():
    ap = argparse.ArgumentParser()
    for a in ("res", "code", "prereg", "result", "tsv"):
        ap.add_argument("--" + a, required=True)
    a = ap.parse_args()
    S6 = os.path.join(a.res, S6REL)
    D = os.path.join(S6, DIR)
    P2 = os.path.join(a.code, "phase2.2")
    NEED = ("cs6_d63_prepare.py", "cs6_d63.py", "cs6_d63_harvest.sh", "cs5_grid.py", "cs5_amatrix.py")

    # GP.1 the pre-registration; GP.2 the programs
    if not os.path.isfile(a.prereg) or sha(a.prereg) != PIN_PREREG:
        stop("the pre-registration given is not the committed %s." % PRE)
    for f in NEED:
        q = subprocess.run(["git", "-C", a.code, "diff", "--quiet", "HEAD", "--", "phase2.2/" + f])
        r = subprocess.run(["git", "-C", a.code, "cat-file", "-e", "HEAD:phase2.2/" + f], stderr=subprocess.DEVNULL)
        if q.returncode or r.returncode:
            stop("%s is not committed, or differs from its committed version." % f)
    sys.path.insert(0, P2)
    prep = load(os.path.join(P2, "cs6_d63_prepare.py"), "d63prep")
    G = load(os.path.join(P2, "cs5_grid.py"), "cs5_grid")
    AM = load(os.path.join(P2, "cs5_amatrix.py"), "cs5_amatrix")
    # GP.3 the committed inputs are what the committed program forms
    F = prep.build(S6)
    tracked = subprocess.run(["git", "-C", a.res, "ls-files", S6REL + "/" + DIR], stdout=subprocess.PIPE, check=True).stdout.decode().split("\n")
    tracked = set(os.path.relpath(t, S6REL + "/" + DIR) for t in tracked if t)
    if not set(F) <= tracked:
        stop("files of d63/ that the program forms are not committed.")
    for p in sorted(F):
        if rd(os.path.join(D, p)) != F[p]:
            stop("d63/%s is not the file the committed program forms from the committed files." % p)
    RUNS, JOBS = prep.runs()
    PTS = prep.points()
    side = {l: s for l, s, i in PTS}
    order = ["R"] + [l for l, s, i in PTS if s == "F"] + ["TS"] + [l for l, s, i in PTS if s == "B"] + ["P"]
    react = ["R"] + [l for l, s, i in PTS if s == "F"]
    # GP.4 every output echoes the committed input beside it
    for r, _, _, _, _ in RUNS:
        o = os.path.join(D, r, "job.out")
        if os.path.isfile(o):
            got = echoed_input(rd(o))
            if got and strip(got) != strip(rd(os.path.join(D, r, "job.inp")).split("\n")):
                stop("%s/job.out does not echo the committed job.inp beside it." % r)
    # GP.5 D56's committed energies and ddE
    d56 = {row["run"]: row for row in csv.DictReader(open(os.path.join(S6, "d56.tsv")), delimiter="\t")}
    surv = {row["design"]: row for row in csv.DictReader(open(os.path.join(S6, "d56_survivors.tsv")), delimiter="\t")}
    des = {row["design"]: row for row in csv.DictReader(open(os.path.join(S6, "d56/DESIGNS.tsv")), delimiter="\t")}
    E = {"control": {}}
    for st in ("R", "TS"):
        row = d56.get("SV_C_ctl_%s" % st)
        if row is None or row["status"] != "measured":
            stop("d56.tsv holds no measured energy for the control at %s." % st)
        E["control"][st] = float(row["E_Eh"])
    ddE56 = {}
    for tag, design in prep.DESIGNS:
        E[design] = {}
        for st in ("R", "TS"):
            row = d56.get("SV_%s_di_%s" % (design, st))
            if row is None or row["status"] != "measured":
                stop("d56.tsv holds no measured energy for %s at %s." % (design, st))
            E[design][st] = float(row["E_Eh"])
        ddE56[design] = ((E[design]["TS"] - E["control"]["TS"]) - (E[design]["R"] - E["control"]["R"])) * H2K
        if design not in surv or abs(ddE56[design] - float(surv[design]["ddE_SV_kcal"])) > 1e-5:
            stop("the ddE of %s formed from d56.tsv is not the one of d56_survivors.tsv." % design)
    # GP.6 the committed potentials at R and TS give the committed map A and the designs' first-order scores
    pts58 = os.path.join(S6, "d58/points.xyz")
    V = {}
    for st in ("R", "TS"):
        v = AM.vpot(os.path.join(S6, "d58/E_ctl_%s" % st), pts58)
        if isinstance(v, str) or len(v) != NSITE:
            stop("the committed potentials of d58/E_ctl_%s could not be read (%s)." % (st, v if isinstance(v, str) else "count"))
        V[st] = v * H2K
    if rd(pts58) != rd(os.path.join(D, "points.xyz")):
        stop("d63/points.xyz is not the committed points file of d58.")
    Amap = np.array([float(l) for l in rd(os.path.join(S6, "A_f42436_d33a.tsv")).split("\n") if l.strip() and not l.startswith("#")])
    if len(Amap) != NSITE or np.abs(V["TS"] - V["R"] - Amap).max() > 1e-4:
        stop("the committed potentials of d58 do not give the committed A_f42436_d33a.tsv.")
    site_of = {d: [int(v) for v in des[d]["sites"].split(",")] for _, d in prep.DESIGNS}
    q_of = {d: np.array([float(v) for v in des[d]["charges_e"].split(",")]) for _, d in prep.DESIGNS}
    for _, d in prep.DESIGNS:
        if abs(float((q_of[d] * Amap[site_of[d]]).sum()) - float(des[d]["first_order_score_kcal"])) > 1e-4:
            stop("the first-order score of %s is not the one of d56/DESIGNS.tsv." % d)
    # GP.7 the committed floor rule gives the committed table of sites at R, TS and P
    rows_s, com = G.read_sites(os.path.join(S6, "sites_f42436.tsv"))
    Q = G.sites_xyz(rows_s)
    FL = G.read_floors(os.path.join(a.res, "phase2.2/cs_stage5/floors.tsv"))
    base = [atoms(rd(os.path.join(S6, "frame_42436", G.STATES[s]))) for s in ("R", "TS", "P")]
    anion = [r["layer"] == "anion" for r in rows_s]

    def adm(geos):
        return G.admitted(G.pair_dist(Q, np.vstack(geos)), FL, len(geos), anion)
    clear0, qneg0, qpos0 = adm(base)
    if len(rows_s) != NSITE or any(abs(qneg0[i] - float(r["q_min_neg"])) > 1e-9 or r["q_min_pos"] != ("none" if qpos0[i] is None else "%.2f" % qpos0[i]) for i, r in enumerate(rows_s)):
        stop("the committed cs5_grid.admitted does not give the admitted charges of the committed sites_f42436.tsv.")

    # the job logs
    exitc, vex = {}, {}
    for j in JOBS:
        lp = os.path.join(D, "run_%s.pbs.out" % j)
        if os.path.isfile(lp):
            for l in rd(lp).split("\n"):
                m = re.match(r"^(\S+) orca_exit=(\d+) normal=(\d+)", l)
                if m:
                    exitc[m.group(1)] = int(m.group(2))
                m = re.match(r"^(\S+) vpot_exit=(\d+)", l)
                if m:
                    vex[m.group(1)] = int(m.group(2))

    # R63.1 the runs
    rows, geo = [], {"R": base[0], "TS": base[1]}
    tag_of = {"control": "C"}
    tag_of.update({d: t for t, d in prep.DESIGNS})
    for r, j, cap, system, p in RUNS:
        o = os.path.join(D, r, "job.out")
        t = rd(o) if os.path.isfile(o) else ""
        normal = "ORCA TERMINATED NORMALLY" in t
        st = "NOT RUN" if not t else ("ENDED NORMALLY" if normal else ("STOPPED AT ITS CAP" if exitc.get(r) == 124 else "DID NOT END NORMALLY"))
        e = final_energy(t) if normal else None
        pot = ""
        if system == "control":
            geo[p] = atoms(rd(os.path.join(D, r, "substrate.xyz")))
            vv = AM.vpot(os.path.join(D, r), os.path.join(D, "points.xyz")) if normal else "not run"
            if isinstance(vv, str) or len(vv) != NSITE:
                pot = "NO POTENTIALS (%s)" % (vv if isinstance(vv, str) else "count")
            else:
                pot = "2626 POTENTIALS"
                V[p] = vv * H2K
        if e is not None:
            E[system][p] = e
        rows.append(dict(run=r, job=j, system=system, point=p, status=st, orca_exit=exitc.get(r, ""), E_Eh="" if e is None else "%.10f" % e, potentials=pot))
    nnorm = sum(1 for x in rows if x["status"] == "ENDED NORMALLY")
    # C_P against D33's committed run at P
    p33 = os.path.join(S6, "d33a/sp_42436_P")
    e33 = final_energy(rd(os.path.join(p33, "job.out"))) if os.path.isfile(os.path.join(p33, "job.out")) else None
    v33 = AM.vpot(p33, os.path.join(S6, "d33a/points.xyz"))
    dP = None if (e33 is None or "P" not in E["control"]) else E["control"]["P"] - e33
    dVP = None if (isinstance(v33, str) or "P" not in V) else float(np.abs(V["P"] / H2K - v33).max())

    dist = lambda X, i, j: float(np.linalg.norm(X[i] - X[j]))
    systems = ["control"] + [d for _, d in prep.DESIGNS]
    rel = {s: {p: (E[s][p] - E[s]["R"]) * H2K for p in order if p in E[s]} for s in systems}
    full = {s: all(p in E[s] for p in order) for s in systems}

    def summary(s):
        """where the highest point lies, the path barrier from R, and from the lowest point on the reactant's side"""
        if not full[s]:
            return None
        top = max(order, key=lambda p: rel[s][p])
        low = min(react, key=lambda p: rel[s][p])
        return dict(top=top, barrier=rel[s][top], low=low, barrier_low=rel[s][top] - rel[s][low], two=rel[s]["TS"])
    SUM = {s: summary(s) for s in systems}

    # R63.4 the map along the path and its check
    first, direct, chk = {}, {}, {}
    others = [p for p in order if p != "R"]
    for _, d in prep.DESIGNS:
        first[d] = {p: float((q_of[d] * (V[p][site_of[d]] - V["R"][site_of[d]])).sum()) for p in others if p in V}
        direct[d] = {p: ((E[d][p] - E["control"][p]) - (E[d]["R"] - E["control"]["R"])) * H2K for p in others if p in E[d] and p in E["control"]}
        if all(p in first[d] and p in direct[d] for p in others):
            chk[d] = measure([first[d][p] for p in others], [direct[d][p] for p in others])
        else:
            chk[d] = None
    if any(chk[d] is None for _, d in prep.DESIGNS):
        word = "NOT FORMED"
    elif all(chk[d][0] <= T_MAP and chk[d][1] <= T_MAP for _, d in prep.DESIGNS):
        word = "PASSES"
    else:
        word = "FAILS"

    # R63.5 the sites along the path, by the committed floor rule; it changes no site
    path_geo = [atoms(F["C_%s/substrate.xyz" % l]) for l, s, i in PTS if s is not None]
    clear1, qneg1, qpos1 = adm(base + path_geo)
    lev = lambda v: 9.0 if v is None else v
    changed = [i for i in range(NSITE) if qneg1[i] != qneg0[i] or lev(qpos1[i]) != lev(qpos0[i])]
    pos025 = [i for i in range(NSITE) if lev(qpos0[i]) <= 0.25]
    neg025 = [i for i in range(NSITE) if qneg0[i] < 0]
    lostp = [i for i in pos025 if lev(qpos1[i]) > 0.25]
    lostn = [i for i in neg025 if qneg1[i] == 0.0]
    any025 = sorted(set(pos025) | set(neg025))
    none = [i for i in any025 if lev(qpos1[i]) > 0.25 and qneg1[i] == 0.0]
    loss = -min(float((clear1[c] - clear0[c]).min()) for c in G.COLS)
    used = {}
    for row in des.values():
        hit = sorted(set(int(v) for v in row["sites"].split(",")) & set(changed))
        if hit:
            used[row["design"]] = hit
    used_sites = sorted(set(int(v) for row in des.values() for v in row["sites"].split(",")))

    # the document
    import textwrap
    P = lambda s, ind=0: "\n".join(textwrap.wrap(" ".join(s.split()), W, initial_indent=" " * ind, subsequent_indent=" " * ind, break_long_words=False))
    head = subprocess.run(["git", "-C", a.res, "rev-parse", "HEAD"], stdout=subprocess.PIPE).stdout.decode().strip()
    f3 = lambda v: "-" if v is None else "%+.3f" % v
    L = ["STAGE 6 - DIAGNOSTIC 63 - RESULT", "The frozen path of frame 42436, without charges and with the charges of three of D56's designs", "=" * W, ""]
    L.append(P("Read by cs6_d63.py under %s, which was committed with the inputs before any job was submitted." % PRE))
    L.append("   results repository at %s" % head[:12])
    L.append("   reader               cs6_d63.py  sha256 %s" % sha(os.path.join(P2, "cs6_d63.py")))
    L.append("   inputs formed by     cs6_d63_prepare.py  sha256 %s" % sha(os.path.join(P2, "cs6_d63_prepare.py")))
    L += ["", P("THE GATES, as they held: GP.1 the pre-registration; GP.2 the programs; GP.3 every input of d63/ is the file the committed program forms; GP.4 every output echoes the committed input beside it; GP.5 D56's energies and ddE; GP.6 the committed potentials give the committed map A and the designs' first-order scores; GP.7 the committed floor rule gives the committed table of sites."), ""]
    L += ["=" * W, "R63.1  THE RUNS", "=" * W, ""]
    cnt = {}
    for x in rows:
        cnt[x["status"]] = cnt.get(x["status"], 0) + 1
    L.append("   " + "; ".join("%s %d" % (k, cnt[k]) for k in ("ENDED NORMALLY", "STOPPED AT ITS CAP", "DID NOT END NORMALLY", "NOT RUN") if k in cnt) + " (of %d)" % len(rows))
    npot = sum(1 for x in rows if x["potentials"] == "2626 POTENTIALS")
    L.append("   control runs with 2626 potentials: %d of 29" % npot)
    for x in rows:
        if x["status"] != "ENDED NORMALLY" or (x["system"] == "control" and x["potentials"] != "2626 POTENTIALS"):
            L.append("   %-10s %s%s" % (x["run"], x["status"], "" if not x["potentials"] else "; " + x["potentials"]))
    L.append(P("C_P against D33's committed run at P (the inputs differ in the stability analysis; no word is put on it): energy %s; potentials, largest difference %s." % (
        "not read" if dP is None else "%+.1e Eh" % dP, "not read" if dVP is None else "%.1e Eh/e" % dVP), 3))
    L += ["", "=" * W, "R63.2 and R63.3  THE PATH, DIRECT (kcal/mol against each system's own R; nothing moves)", "=" * W, ""]
    L.append("   point  C0-C12  O7-C8    control   %s" % "   ".join("%-9s" % d for _, d in prep.DESIGNS))
    for p in order:
        L.append("   %-5s  %6.3f  %6.3f  %9s   %s" % (p, dist(geo[p], 0, 12) if p in geo else float("nan"), dist(geo[p], 7, 8) if p in geo else float("nan"),
                                                     f3(rel["control"].get(p)), "   ".join("%-9s" % f3(rel[d].get(p)) for _, d in prep.DESIGNS)))
    L.append("")
    for s in systems:
        S = SUM[s]
        if S is None:
            L.append(P("%s: NOT FORMED, %d of %d geometries measured." % (s, len(rel[s]), len(order)), 3))
            continue
        t = "%s: highest point at %s (%+.3f); the TS frame %+.3f; lowest point on the reactant's side at %s (%+.3f); path barrier %.3f from R, %.3f from that lowest point." % (
            s, S["top"], S["barrier"], S["two"], S["low"], rel[s][S["low"]], S["barrier"], S["barrier_low"])
        L.append(P(t, 3))
        if s != "control" and SUM["control"] is not None:
            L.append("   %s PATH LOWERING %+.3f from R, %+.3f from the lowest points; D56's two-frame ddE %+.3f" % (
                s, S["barrier"] - SUM["control"]["barrier"], S["barrier_low"] - SUM["control"]["barrier_low"], ddE56[s]))
    L.append(P("No line is drawn and no word is put on a design. S_n10_k1 stands on two sites (592, 2150) that lose a floor at some path geometries (R63.5).", 3))
    L += ["", "=" * W, "R63.4  THE MAP ALONG THE PATH AND ITS CHECK", "=" * W, ""]
    L.append(P("First order: the sum over a design's charges of q [V(geometry) - V(R)] at its sites. Direct: [E(design) - E(control)] at the geometry less the same at R. relative RMS = RMS(map - direct) / RMS(direct) over the 30 geometries other than R; largest = |largest |map| - largest |direct|| / largest |direct|. Tolerance %.2f for both, for every design." % T_MAP, 3))
    for _, d in prep.DESIGNS:
        c = chk[d]
        L.append("   %-10s %s" % (d, "not formed: %d of 30 first-order and %d of 30 direct values" % (len(first[d]), len(direct[d])) if c is None else "relative RMS %.3f   largest %.3f%s" % (c[0], c[1], "" if c[0] <= T_MAP and c[1] <= T_MAP else "   OUTSIDE")))
    L += ["", "   THE PATH MAP: %s" % word, ""]
    L += ["=" * W, "R63.5  THE SITES ALONG THE PATH (the committed floor rule; reported, it changes no site)", "=" * W, ""]
    L.append(P("With the 28 path geometries added to R, TS and P: %d of %d sites would admit other charges than the committed table gives them. Of the %d sites that admit a charge of 0.25 e, %d would lose +0.25 e, %d would lose -0.25 e and %d would admit neither. The largest loss of clearance is %.3f A." % (
        len(changed), NSITE, len(any025), len(lostp), len(lostn), len(none), loss), 3))
    L.append(P("Of the %d sites D56's designs use, %d are among them: %s." % (len(used_sites), len(set(used_sites) & set(changed)), "; ".join("%s %s" % (k, ",".join(str(v) for v in used[k])) for k in sorted(used)) or "none"), 3))
    L += ["", "=" * W, "WHAT THIS CANNOT SAY (section 6 of the pre-registration, in short; its own words govern)", "=" * W, ""]
    L.append(P("Frozen geometries, one frame, in vacuo, bare charges, the working level. The path is the enzyme's, found at another level of theory inside the protein. The four legs and the fifth leg are not read on the path. A map that PASSES agrees with direct runs for three designs of D56; it is first order. No design is kept, dropped or called a result on any number here."))
    L += ["", "Runs: %d of %d ended normally. THE PATH MAP: %s." % (nnorm, len(rows), word)]
    txt = "\n".join(L) + "\n"
    with open(a.result, "w") as f:
        f.write(txt)
    cols = ["run", "job", "system", "point", "status", "orca_exit", "E_Eh", "potentials"]
    with open(a.tsv, "w") as f:
        f.write("\t".join(cols) + "\n")
        for x in rows:
            f.write("\t".join(str(x[c]) for c in cols) + "\n")
    with open(os.path.join(os.path.dirname(os.path.abspath(a.tsv)), "d63_path.tsv"), "w") as f:
        f.write("# the frozen path of frame 42436, cs6_d63.py (DIAGNOSTIC 63). kcal/mol. E_rel: against the system's own R.\n")
        f.write("# first_order and direct: the change of a design's energy against the control's, less the same at R (R63.4).\n")
        f.write("# word of the path map: %s (tolerance %.2f, pre-registration section 3)\n" % (word, T_MAP))
        f.write("system\tpoint\torder\tC0_C12_A\tO7_C8_A\tE_rel\tfirst_order\tdirect\n")
        for s in systems:
            for k, p in enumerate(order):
                g = geo.get(p)
                f.write("%s\t%s\t%d\t%s\t%s\t%s\t%s\t%s\n" % (s, p, k, "" if g is None else "%.4f" % dist(g, 0, 12), "" if g is None else "%.4f" % dist(g, 7, 8),
                                                         "" if p not in rel[s] else "%.6f" % rel[s][p],
                                                         "" if s == "control" or p not in first.get(s, {}) else "%.6f" % first[s][p],
                                                         "" if s == "control" or p not in direct.get(s, {}) else "%.6f" % direct[s][p]))
    print(txt, end="")


if __name__ == "__main__":
    main()
