#!/bin/bash
# cs6_d62q_firstjob.sh look | collect | commit | release
# THE FIRST-JOB CHECK of the first band of the SECOND SET OF INPUTS of DIAGNOSTIC 62, round 3, part 2c (d62q;
# STAGE6_DIAGNOSTIC62_NOTE14_20261223.txt; the rules are STAGE6_DIAGNOSTIC62_NOTE13_20261222.txt's, section 4, unchanged).
# It is cs6_d62n_firstjob.sh with the folder and names exchanged and an early look added. It is committed, with
# cs6_d62q_firstjob.py and cs6_d62q_early.py, before it is used.
#   look     AN EARLY LOOK, minutes after the band has started: brings ORCA's starting path (each geometry's comment
#            line replaced by its number) and the band's output so far down to ORCA's line "Starting iterations:" into a
#            scratch folder in Downloads, and runs the committed cs6_d62q_early.py on them: are the two ends of the
#            starting path where they were relaxed? It is not the check, decides nothing in the text, puts nothing into
#            a repository and changes nothing on hpc1.
#   collect  the check itself, once the band has printed its first round: brings what the check reads, places it in the
#            results repository as a snapshot, and runs the committed check program on it. It commits nothing.
#   commit   commits the snapshot and the check's result in the results repository. It does not push.
#   release  only when the committed, pushed result reads PASSED: records it beside the folder on hpc1 and lets the
#            committed submit.sh submit the other two bands.
# It deletes nothing, here or on hpc1.
set -uo pipefail
R="${CS6_RESULTS:-$HOME/Desktop/chorismate-thesis-results}"
C="${CS6_CODE:-$HOME/Desktop/chorismate-thesis-code}"
S=phase2.2/cs_stage6
DIR=d62q
BAND=Q_n06_band
JOB=QB06
SNAP=d62q_firstjob
NOTE13=STAGE6_DIAGNOSTIC62_NOTE13_20261222.txt
NOTE14=STAGE6_DIAGNOSTIC62_NOTE14_20261223.txt
RESULT=STAGE6_DIAGNOSTIC62_NOTE14_FIRSTJOB_RESULT_20261223.txt
PIN_NOTE13=bdd0b43268f72616bf08052b350cd98cb9f5b4c599ec2ed8736dd9bb3e55f4ca
PIN_NOTE14=d396c36e66ca1f0995d1ba581172b84fbc2b9320ca4805f82381e29562aaa5f1
PIN_INPUTS=ce0cfb44ae679f761fd512096d9a6b2064de196ed9476415d24a2b0134bafcfe
SUBJECT="[retained-final] d62 round 3, 2c, the bands, second set of inputs: the first-job check of the first band"
H="${CS6_HPC:-18660916@hpc}"
W=/home/18660916/system_development/phase2.2/cs_stage6
ROW='^ +(LBFGS|VPO|FIRE|BFGS) +[0-9]+ '
say()  { echo "   $*"; }
step() { echo; echo "== $*"; }
die()  { echo; echo "STOPPED: $*"; echo "Nothing was pushed and nothing was deleted, here or on hpc1. Send Claude everything printed above."; exit 1; }
sha()  { sha256sum "$1" | cut -c1-64; }
shaof() { git -C "$1" show "HEAD:$2" 2> /dev/null | sha256sum | cut -c1-64; }
clean() { [ -z "$(git -C "$1" status --porcelain --untracked-files=all)" ]; }
level() { git -C "$1" fetch -q origin && [ "$(git -C "$1" rev-parse HEAD)" = "$(git -C "$1" rev-parse "origin/$2")" ]; }
RETRY="${CS6_RETRY:-20}"
CM="$HOME/.ssh/cm-d62qk-%C"
SO=(-o ConnectTimeout=20 -o ControlMaster=auto -o "ControlPath=$CM" -o ControlPersist=15m -o ServerAliveInterval=15 -o ServerAliveCountMax=4)
closecm() { ssh -o "ControlPath=$CM" -O exit "$H" > /dev/null 2>&1 || true; }
openmaster() { ssh -o "ControlPath=$CM" -O check "$H" > /dev/null 2>&1 || ssh "${SO[@]}" -fN "$H" > /dev/null 2>&1 < /dev/null || true; }
rsh() {   # a command on hpc1; a login that fails (ssh's exit 255) is tried again, 4 times in all
  local k rc
  for k in 1 2 3 4; do
    rc=0; ssh "${SO[@]}" "$H" "$@" < /dev/null || rc=$?
    if [ "$rc" != 255 ]; then return "$rc"; fi
    if [ "$k" -lt 4 ]; then echo "   (hpc1 did not answer; trying again in $RETRY s, try $((k + 1)) of 4)" >&2; sleep "$RETRY"; fi
  done
  return 255
}
hpc_there() {
  command -v ssh > /dev/null || die "ssh is not installed on this PC."
  mkdir -p "$HOME/.ssh"; trap closecm EXIT; openmaster
  rsh "[ -d $W/$DIR/$BAND ]" || die "hpc1 did not answer, or $W/$DIR/$BAND is not there. Is the VPN on?"
}
committed_tools() {   # this script and the check program are the code repository's committed, pushed files
  for t in git sha256sum python3 bash awk sed grep; do command -v "$t" > /dev/null || die "$t is not installed on this PC."; done
  [ -e "$C/.git" ] && [ -d "$R/.git" ] || die "the two repositories are not where they are expected."
  [ "$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)" = "$(cd "$C/phase2.2" && pwd)" ] || die "run this script from the code repository ($C/phase2.2), not from a copy."
  clean "$C" || die "the code repository has uncommitted or untracked files."
  git -C "$C" ls-files --error-unmatch phase2.2/cs6_d62q_firstjob.sh phase2.2/cs6_d62q_firstjob.py phase2.2/cs6_d62q_early.py > /dev/null 2>&1 || die "the check's programs are not committed in the code repository. Run Q2 (and PUSH QC) first."
  level "$C" tier1-realism || die "the code repository is not level with GitHub. Run the push line PUSH QC first."
  [ "$(shaof "$R" "$S/$NOTE13")" = "$PIN_NOTE13" ] && [ "$(shaof "$R" "$S/$NOTE14")" = "$PIN_NOTE14" ] && [ "$(shaof "$R" "$S/$DIR/INPUT_CHECKSUMS.sha256")" = "$PIN_INPUTS" ] || die "NOTE 13, NOTE 14 and the inputs of $DIR are not committed in the results repository as the check is pinned to them. Run Q1 (and PUSH QR) first."
}
geoms() {   # ORCA's many-geometry file on hpc1, each geometry's comment line replaced by its number: no energy is brought
  rsh "if [ -s $W/$DIR/$BAND/$1 ]; then awk 'NR==1{n=\$1} {k=(NR-1)%(n+2)} k==1{print \"geometry \" int((NR-1)/(n+2))+1; next} {print}' $W/$DIR/$BAND/$1; fi"
}
case "${1:-}" in
look)
  echo "QL early look at $(date)"
  committed_tools
  hpc_there
  REC="$(rsh "cat $W/${DIR}_SUBMITTED.txt 2> /dev/null" | grep "^$JOB [0-9]" | tail -n 1)"
  [ -n "$REC" ] || die "the first band ($JOB) has no record of its submission on hpc1."
  say "submitted as: $REC"
  N="$(rsh "cd $W/$DIR && sha256sum -c --quiet INPUT_CHECKSUMS.sha256 > /dev/null 2>&1 && sha256sum INPUT_CHECKSUMS.sha256 | cut -c1-64" | tail -n 1)"
  [ "$N" = "$PIN_INPUTS" ] || die "the inputs of $DIR on hpc1 are not the committed ones."
  IP="$(geoms job_initial_path_trj.xyz)" || die "the band's starting path could not be read."
  [ -n "$IP" ] || die "the band has not written its starting path yet: it has not started, or is in its first minute. Run QS for its state, and this again in a few minutes."
  HEAD="$(rsh "if [ -s $W/$DIR/$BAND/job.out ]; then sed -n '1,/^Starting iterations:/p' $W/$DIR/$BAND/job.out; fi")" || die "the band's output could not be read."
  if printf '%s\n' "$IP" | grep -q -E 'E +-?[0-9]+\.[0-9]+'; then die "the starting path still carries an energy in a comment line. Nothing was written: tell Claude."; fi
  T="$HOME/Downloads/cs_d62q_early_$(date +%Y%m%d_%H%M%S)"
  mkdir "$T" || die "could not create $T"
  printf '%s\n' "$IP" > "$T/initial_path.xyz"
  printf '%s\n' "$HEAD" > "$T/job.out.sofar"
  say "brought into $T (a scratch folder, in no repository): $(sha "$T/initial_path.xyz" | cut -c1-16)... initial_path.xyz, $(grep -c '' "$T/job.out.sofar") lines of output so far"
  step "the early look: the committed program, cs6_d62q_early.py"
  OUT="$(python3 "$C/phase2.2/cs6_d62q_early.py" "$R/$S" "$T")" || die "the early look's program stopped: tell Claude."
  printf '%s\n' "$OUT" | tee "$T/EARLY_LOOK.txt"
  echo
  if printf '%s\n' "$OUT" | grep -q '^EARLY LOOK: BOTH ENDS OF THE STARTING PATH ARE IN PLACE$'; then
    echo "QL DONE: the two ends are where they were relaxed. Leave the band running. Next: send Claude this printout; QH1 when QS shows a round printed."
  else
    echo "QL DONE: the early look does not find both ends in place. Send Claude this printout now. To stop the band (your decision; it deletes nothing):"
    echo "   ssh $H \"bash -lc 'qdel ${REC#* }'\""
  fi
  ;;
collect)
  echo "QH1 collect at $(date)"
  committed_tools
  clean "$R" || die "the results repository has uncommitted or untracked files. If a collect was made before, run the commit step, or tell Claude."
  level "$R" main || die "the results repository is not level with GitHub. Push or pull first."
  [ ! -e "$R/$S/$SNAP" ] && [ ! -e "$R/$S/$RESULT" ] || die "a first-job check is in the results repository already. It is made once."
  hpc_there
  step "1. The first band on hpc1"
  REC="$(rsh "cat $W/${DIR}_SUBMITTED.txt 2> /dev/null" | grep "^$JOB [0-9]" | tail -n 1)"
  [ -n "$REC" ] || die "the first band ($JOB) has no record of its submission on hpc1."
  say "submitted as: $REC"
  N="$(rsh "cd $W/$DIR && sha256sum -c --quiet INPUT_CHECKSUMS.sha256 > /dev/null 2>&1 && sha256sum INPUT_CHECKSUMS.sha256 | cut -c1-64" | tail -n 1)"
  [ "$N" = "$PIN_INPUTS" ] || die "the inputs of $DIR on hpc1 are not the committed ones."
  say "its inputs on hpc1 are the committed ones"
  NR="$(rsh "if [ -s $W/$DIR/$BAND/job.out ]; then grep -c -E '$ROW' $W/$DIR/$BAND/job.out; else echo none; fi" | tail -n 1)"
  [ "$NR" != none ] || die "the first band has no output yet. Run this again when QS shows a round printed."
  ST="$(rsh "grep -c '^Starting iterations' $W/$DIR/$BAND/job.out" | tail -n 1)"
  { [ "$ST" -ge 1 ] && [ "$NR" -ge 1 ]; } 2> /dev/null || die "the first band has not printed its first round yet. Run this again later."
  say "rounds printed so far: $NR"
  step "2. The snapshot: brought from hpc1, nothing changed there"
  HEAD="$(rsh "sed -n '1,/^Starting iterations:/p' $W/$DIR/$BAND/job.out")" || die "the band's output could not be read."
  IP="$(geoms job_initial_path_trj.xyz)" || die "the band's starting path could not be read."
  MEP="$(geoms job_MEP_trj.xyz)" || die "the band's path so far could not be read."
  LS="$(rsh "cd $W/$DIR/$BAND && ls -l --time-style=long-iso | awk '{print \$5, \$6, \$7, \$8}'")" || die "the band's folder could not be listed."
  [ -n "$HEAD" ] || die "the band's output came back empty."
  if printf '%s\n%s\n' "$IP" "$MEP" | grep -q -E 'E +-?[0-9]+\.[0-9]+'; then die "a geometry file still carries an energy in a comment line. Nothing was written: tell Claude."; fi
  T="$R/$S/$SNAP"
  mkdir "$T" || die "could not create $T"
  printf '%s\n' "$HEAD" > "$T/job.out.head"
  echo "$NR" > "$T/ROUNDS.txt"
  if [ -n "$IP" ]; then printf '%s\n' "$IP" > "$T/initial_path.xyz"; else say "(ORCA's starting path was not found on hpc1 under the name job_initial_path_trj.xyz)"; fi
  if [ -n "$MEP" ]; then printf '%s\n' "$MEP" > "$T/MEP.xyz"; else say "(ORCA's path so far was not found on hpc1 under the name job_MEP_trj.xyz)"; fi
  printf '%s\n' "$LS" > "$T/LISTING.txt"
  { echo "snapshot of $DIR/$BAND for the first-job check, taken $(date) while the band ran ($REC)"; echo "job.out.head: the band's output down to ORCA's line Starting iterations:"; echo "initial_path.xyz, MEP.xyz: ORCA's job_initial_path_trj.xyz and job_MEP_trj.xyz, each geometry's comment line replaced by its number"; echo "LISTING.txt: the files of the band's folder on hpc1 (size, date, time, name)"; } > "$T/SNAPSHOT.txt"
  ( cd "$T" && for f in *; do [ "$f" = SNAPSHOT.sha256 ] || sha256sum "$f"; done > SNAPSHOT.sha256 ) || die "the snapshot's list could not be written."
  sed 's/^/   /' "$T/SNAPSHOT.sha256"
  say "files in the band's folder on hpc1: $(grep -c . "$T/LISTING.txt")"
  step "3. The check: the committed program, cs6_d62q_firstjob.py"
  OUT="$(python3 "$C/phase2.2/cs6_d62q_firstjob.py" "$R/$S" "$T")" || die "the check program stopped. The snapshot stays in $T, uncommitted: tell Claude."
  printf '%s\n' "$OUT" > "$R/$S/$RESULT"
  cat "$R/$S/$RESULT"
  echo
  echo "== COLLECTED. Nothing is committed yet, and nothing was changed on hpc1."
  echo "   The result is $R/$S/$RESULT"
  echo "QH1 DONE: the first-job check is made. Its result is printed above. Next: send Claude this printout, then QH2."
  ;;
commit)
  echo "QH2 commit at $(date)"
  committed_tools
  if git -C "$R" ls-files --error-unmatch "$S/$RESULT" > /dev/null 2>&1 && clean "$R"; then die "the first-job check is committed already. If it is not pushed, the push line PUSH QK is next."; fi
  [ -d "$R/$S/$SNAP" ] && [ -s "$R/$S/$RESULT" ] || die "there is no collected first-job check to commit. Run the collect step first."
  ( cd "$R/$S/$SNAP" && sha256sum -c --quiet SNAPSHOT.sha256 ) || die "a file of the snapshot does not match its list."
  WORD="$(grep '^FIRST-JOB CHECK: ' "$R/$S/$RESULT" | tail -n 1)"
  [ -n "$WORD" ] || die "the result has no word."
  [ "$(git -C "$R" status --porcelain --untracked-files=all | grep -v -c " $S/$SNAP/\| $S/$RESULT\$")" = 0 ] || die "the results repository holds other uncommitted files."
  git -C "$R" add "$S/$SNAP" "$S/$RESULT" || die "git add failed."
  NF="$(git -C "$R" diff --cached --name-only | wc -l)"
  git -C "$R" commit -q -m "$SUBJECT" -m "The first-job check of Q_n06_band, the first band of the second set of inputs (the text, section 3, 2c; NOTE 13, section 4, K1 to K3, kept unchanged by NOTE 14), made by the committed cs6_d62q_firstjob.py on a snapshot brought from hpc1 while the band ran: the band's output down to ORCA's line Starting iterations:, its starting path and its path so far, with no energy of a geometry of the band. Its word: $WORD" -m "$NF files: the snapshot ($SNAP) and the result. By R62.13 nothing here is quoted as a result on a design." -m "Co-Authored-By: Claude Fable 5.2 <noreply@anthropic.com>
Claude-Session: https://claude.ai/code/session_01F3vG9e2HqrawvyQuL6J8Ke" || die "the commit failed."
  clean "$R" || die "something is left uncommitted after the commit."
  git -C "$R" log -1 --format='   committed: %h %s'
  say "$WORD"
  say "result sha256 $(sha "$R/$S/$RESULT")"
  echo
  echo "QH2 DONE: the first-job check is committed in the results repository, not pushed. Next: the push line PUSH QK."
  ;;
release)
  echo "QH3 release at $(date)"
  committed_tools
  clean "$R" || die "the results repository has uncommitted or untracked files."
  level "$R" main || die "the results repository is not level with GitHub. Run the push line PUSH QK first."
  git -C "$R" ls-files --error-unmatch "$S/$RESULT" > /dev/null 2>&1 || die "the first-job check's result is not committed."
  WORD="$(git -C "$R" show "HEAD:$S/$RESULT" | grep '^FIRST-JOB CHECK: ' | tail -n 1)"
  say "the committed result reads: $WORD"
  [ "$WORD" = "FIRST-JOB CHECK: PASSED" ] || die "the first-job check did not pass, so no other band is submitted (the text, section 3, 2c; NOTE 13, section 4). What is done next is Jessica's decision, by a dated note."
  hpc_there
  RS="$(shaof "$R" "$S/$RESULT")"
  rsh "if [ -e $W/${DIR}_FIRSTJOB_CHECK.txt ]; then echo 'recorded before:'; else echo 'PASSED $RS' > $W/${DIR}_FIRSTJOB_CHECK.txt && echo 'recorded now:'; fi; head -n 1 $W/${DIR}_FIRSTJOB_CHECK.txt" | sed 's/^/   /'
  [ "$(rsh "head -n 1 $W/${DIR}_FIRSTJOB_CHECK.txt" | tail -n 1)" = "PASSED $RS" ] || die "the record on hpc1 is not this result's. Nothing was submitted."
  OUT="$(rsh "bash -lc 'bash $W/$DIR/submit.sh rest'" 2>&1)"
  echo "$OUT" | sed 's/^/   | /'
  REC="$(rsh "cat $W/${DIR}_SUBMITTED.txt 2> /dev/null" | grep "^QB[0-9]* [0-9]")"
  if echo "$OUT" | grep -q "^submitted: 3 of 3\$" && [ "$(echo "$REC" | grep -c .)" = 3 ]; then
    echo; echo "QH3 DONE: the first-job check is recorded on hpc1 and all three bands have a record of their submission:"
    echo "$REC" | sed 's/^/   /'; echo "Next: QS, whenever you like. Send Claude this printout."
  else
    die "the other two bands were not both submitted. What hpc1 said is printed above. A job that was submitted stays submitted; run this again later and it submits only the rest."
  fi
  ;;
*) echo "say look, collect, commit or release"; exit 1 ;;
esac
