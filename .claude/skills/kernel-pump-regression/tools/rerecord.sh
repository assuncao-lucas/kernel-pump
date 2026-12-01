#!/usr/bin/env bash
#
# Re-record the golden set from a new baseline binary.
#
# Use it when the baseline behaviour changes on purpose, for example when solver seeding was added.
# The golden set must be recorded with the full CPLEX on the machine verify.sh will run on.
# CPLEX Community cannot do it: most instances in CASES.tsv exceed its size limit.
#
# Usage:
#   tools/rerecord.sh <kp-binary> <instance-dir> [runs=3]
#
# For every case in golden/CASES.tsv, the script runs the binary <runs> times and compares the
# outputs on every field except the two wall-clock ones.
#   - The case is stable if all runs agree. Its first output becomes the new record.
#   - The case is unstable if any run differs. It moves from CASES.tsv to EXCLUSIONS.tsv.
#
# Then the script makes these changes:
#   - It replaces golden/sol/ with the new records.
#   - It writes the current HEAD to golden/bin/BASELINE_COMMIT.
#   - It copies the binary to golden/bin/kp_baseline (git-ignored), so adjudicate.sh compares
#     against it.
#   - It appends a section to golden/MANIFEST.
# Review the result with `git diff --stat` and commit it.
#
# Rules: run it on an idle machine and never compile while it runs (see SKILL.md). It takes about
# <runs> x 30 minutes. Build the binary from a committed tree: the script refuses to run if src/,
# include/, extern/ or settings/ have uncommitted changes, because the record must match
# BASELINE_COMMIT.

set -u

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
GOLDEN="$HERE/golden"
REPO="$(cd "$HERE/../../.." && pwd)"

KP="${1:-}"
INSTDIR="${2:-}"
RUNS="${3:-3}"

if [ -z "$KP" ] || [ -z "$INSTDIR" ]; then
	echo "usage: $0 <kp-binary> <instance-dir> [runs=3]" >&2
	exit 2
fi
KP="$(cd "$(dirname "$KP")" && pwd)/$(basename "$KP")"
[ -x "$KP" ] || { echo "rerecord.sh: no kp binary at $KP" >&2; exit 2; }
[ -d "$INSTDIR" ] || { echo "rerecord.sh: instance directory not found: $INSTDIR" >&2; exit 2; }
[ "$RUNS" -ge 3 ] 2>/dev/null || { echo "rerecord.sh: use at least 3 runs (see MANIFEST: 2 was too weak)" >&2; exit 2; }

dirty="$(git -C "$REPO" status --porcelain -- src include extern settings CMakeLists.txt)"
if [ -n "$dirty" ]; then
	echo "rerecord.sh: uncommitted changes in the code; commit them and rebuild first:" >&2
	echo "$dirty" >&2
	exit 2
fi
COMMIT="$(git -C "$REPO" rev-parse HEAD)"

STAGE="$(mktemp -d "${TMPDIR:-/tmp}/kp-rerecord-XXXXXX")"
for r in $(seq 1 "$RUNS"); do mkdir -p "$STAGE/run$r"; done
mkdir -p "$STAGE/sol"
: >"$STAGE/unstable.tsv"

strip() { grep -vE '^(total time \(s\)|time building kernel and buckets \(s\)):' "$1"; }

total=$(($(wc -l <"$GOLDEN/CASES.tsv") - 1))
n=0; stable=0; unstable=0

echo "binary    : $KP  (sha256(16) $(sha256sum "$KP" | cut -c1-16))"
echo "commit    : $COMMIT"
echo "cases     : $total x $RUNS runs"
echo "staging   : $STAGE"
echo

while IFS=$'\t' read -r tier cfg inst seed tl; do
	[ "$tier" = "tier" ] && continue
	n=$((n + 1))
	f="s_${cfg}_${inst}_${seed}.sol"
	for r in $(seq 1 "$RUNS"); do
		"$KP" "$INSTDIR/$inst.mps" -c "$REPO/settings/all/$cfg.cfg" \
			seed="$seed" solutionFolder="$STAGE/run$r" timeLimit="$tl" >/dev/null 2>&1
	done
	distinct=$(for r in $(seq 1 "$RUNS"); do
		if [ -f "$STAGE/run$r/$f" ]; then strip "$STAGE/run$r/$f" | sha256sum; else echo missing; fi
	done | sort -u | wc -l)
	if [ "$distinct" -eq 1 ] && [ -f "$STAGE/run1/$f" ]; then
		cp "$STAGE/run1/$f" "$STAGE/sol/$f"
		stable=$((stable + 1))
	else
		printf '%s\t%s\t%s\t%s\t%s\t%s\n' "$tier" "$cfg" "$inst" "$seed" "$tl" \
			"unstable when re-recorded at ${COMMIT:0:8}: $distinct distinct outcomes in $RUNS runs (or no output)" \
			>>"$STAGE/unstable.tsv"
		unstable=$((unstable + 1))
	fi
	printf '\r[%d/%d] stable=%d unstable=%d' "$n" "$total" "$stable" "$unstable"
done <"$GOLDEN/CASES.tsv"
echo

if [ "$stable" -eq 0 ]; then
	echo "rerecord.sh: no stable case; golden set left untouched (outputs in $STAGE)" >&2
	exit 1
fi

# apply: records, case list, exclusions, baseline commit and binary, manifest
rm -f "$GOLDEN/sol/"*.sol
cp "$STAGE/sol/"*.sol "$GOLDEN/sol/"
if [ -s "$STAGE/unstable.tsv" ]; then
	cat "$STAGE/unstable.tsv" >>"$GOLDEN/EXCLUSIONS.tsv"
	# keep in CASES.tsv only the cases that have a record
	{
		head -1 "$GOLDEN/CASES.tsv"
		tail -n +2 "$GOLDEN/CASES.tsv" | while IFS=$'\t' read -r tier cfg inst seed tl; do
			[ -f "$GOLDEN/sol/s_${cfg}_${inst}_${seed}.sol" ] && printf '%s\t%s\t%s\t%s\t%s\n' "$tier" "$cfg" "$inst" "$seed" "$tl"
		done
	} >"$STAGE/CASES.tsv"
	cp "$STAGE/CASES.tsv" "$GOLDEN/CASES.tsv"
fi
echo "$COMMIT" >"$GOLDEN/bin/BASELINE_COMMIT"
cp "$KP" "$GOLDEN/bin/kp_baseline"
{
	echo
	echo "Re-recorded $(date -Is)"
	echo "--------------------------------------------"
	echo "baseline commit : $COMMIT"
	echo "baseline binary : bin/kp_baseline   sha256(16): $(sha256sum "$KP" | cut -c1-16)"
	echo "machine         : $(uname -srm), $(nproc) cpus"
	echo "screen          : $RUNS runs per case, all fields except the two wall-clock ones"
	echo "result          : $stable cases re-recorded, $unstable moved to EXCLUSIONS.tsv"
	echo "This record supersedes the sol/ files described above; the sections above"
	echo "remain as the history of how the case list was chosen."
} >>"$GOLDEN/MANIFEST"

echo "re-recorded $stable cases, excluded $unstable"
echo "review with: git -C \"$REPO\" diff --stat -- .claude/skills/kernel-pump-regression"
rm -rf "$STAGE"
