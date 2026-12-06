#!/usr/bin/env bash
# Compare exact mode (-n) of two trahrhe versions: by default the last commit
# that used Maxima (e8031b3~1) and v7.0.0 (native solver). Results are in
# docs/solver-benchmark.md.
#
#   bench/solver/run.sh [-o OUT] [--old REF] [--new REF] [PHASE...]
#
# PHASE is any of build gen check bench chart (default: all, in this order).
#   build : extract both versions (git archive) and build them in Release
#   gen   : header generation time, 3 sequential runs per case and mode
#   check : rank and tiled checks of every header (test/rank/), counting the
#           closed-form fallbacks to the dichotomic search
#   bench : run time of the generated inversion at the large parameters of
#           the roundtrip tests (RC_BENCH in test/rank/rank_check.h), every
#           mode, BENCH_RUNS processes per case (default 5): one full
#           inversion untiled, the level functions on random tile paths tiled
#   chart : docs/assets/solver-benchmark.svg, docs/assets/dichotomy-vs-exact.svg
#           and OUT/tables.md (chart.py)
#
# Needs nix (Maxima, bison and flex come from the flake's pinned nixpkgs) and
# the dev shell (`nix develop`) for the build dependencies. Takes ~30 min,
# mostly the Maxima runs and the run-time benchmark. Run it on an idle machine: gen is timed.
set -euo pipefail

REPO=$(git -C "$(dirname "$0")" rev-parse --show-toplevel)
HERE=$REPO/bench/solver
OUT=$REPO/build/bench-solver
OLD_REF=e8031b3~1
NEW_REF=v7.0.0
PHASES=()
while (($#)); do
	case $1 in
	-o) OUT=$(realpath -m "$2"); shift 2 ;;
	--old) OLD_REF=$2; shift 2 ;;
	--new) NEW_REF=$2; shift 2 ;;
	-h | --help) sed -n '2,19p' "$0" | sed 's/^# \{0,1\}//'; exit 0 ;;
	*) PHASES+=("$1"); shift ;;
	esac
done
((${#PHASES[@]})) || PHASES=(build gen check bench chart)

declare -A REF=([old]=$OLD_REF [new]=$NEW_REF)
cli() { echo "$OUT/src/$1/build/cli/trahrhe"; }

# The domains and -n modes of test/CMakeLists.txt, each with its dichotomy
# counterpart (same tile level without -n).
# name|rank file|domain|modes
CASES=(
	"tri3|tri3.c|[N]->{[i,j,k]: 0<=i<N and 0<=j<=i and 0<=k<=j}|t0 t0n t1 t1n t2 t2n t3 t3n"
	"nmax3|nmax3.c|[NMAX] -> { [t1,t2,t3] : 0 <= t1 <= NMAX-1 and 0 <= t2 <= NMAX-1 and t1 <= t3 <= NMAX-1 and NMAX>=1}|t0 t0n t2 t2n t3 t3n"
	"nm3|nm3.c|[N, M] -> { [i, j, k] : N >= 11 and M >= 101 and 0 <= i < N and i <= j < M and j < k < N }|t0 t0n t2 t2n t3 t3n"
	"syr2k|syr2k.c|[_PB_N, _PB_M] -> { [t1, t2] : _PB_M > 0 and t1 < _PB_N and 0 <= t2 <= t1 }|t0 t0n t2 t2n"
	"rect2|rect2.c|[N, M] -> { [i, j] : 0 <= i < N and 0 <= j < M }|t0 t0n t2 t2n"
	"tri3m|tri3m.c|[N, M] -> { [i, j, k] : 0 <= i < N and 0 <= j <= i and 0 <= k <= M }|t0 t0n t2 t2n t3 t3n"
	"line1|line1.c|[N] -> { [i] : 3 <= i <= N + 2 }|t0 t0n t1 t1n"
	"longnames|longnames.c|[LONG_PARAMETER_NAME] -> { [very_long_iterator_a, very_long_iterator_b] : 0 <= very_long_iterator_a < LONG_PARAMETER_NAME and 0 <= very_long_iterator_b <= very_long_iterator_a }|t0 t0n t2 t2n"
)

flags() { # t2n -> "-t2 -n"
	local f="-t${1//[!0-9]/}"
	[[ $1 == *n ]] && f="$f -n"
	echo "$f"
}

mkdir -p "$OUT"
TOOLS=$OUT/tools
if [[ ! -e $TOOLS/maxima ]]; then
	for p in maxima bison flex; do
		nix build --inputs-from "$REPO" "nixpkgs#$p" -o "$TOOLS/$p"
	done
fi
export PATH=$TOOLS/maxima/bin:$TOOLS/bison/bin:$TOOLS/flex/bin:$PATH

phase_build() {
	for v in old new; do
		local src=$OUT/src/$v
		rm -rf "$src"
		mkdir -p "$src"
		git -C "$REPO" archive "${REF[$v]}" | tar -x -C "$src"
		echo "== build $v (${REF[$v]})"
		cmake -S "$src" -B "$src/build" -DCMAKE_BUILD_TYPE=Release \
			-DTRAHRHE_BUILD_TESTS=OFF >"$OUT/build-$v.log"
		cmake --build "$src/build" -j "$(nproc)" >>"$OUT/build-$v.log"
	done
}

phase_gen() {
	echo "version case mode run seconds rc" >"$OUT/gen.txt"
	for c in "${CASES[@]}"; do
		IFS='|' read -r name _rank dom modes <<<"$c"
		for m in $modes; do
			for v in old new; do
				mkdir -p "$OUT/headers/$v"
				for r in 1 2 3; do
					local t0 t1 rc=0
					t0=$(date +%s.%N)
					# shellcheck disable=SC2046
					"$(cli $v)" -q -g -o "$OUT/headers/$v/$name-$m.h" --domain "$dom" \
						$(flags "$m") >"$OUT/headers/$v/$name-$m.log" 2>&1 || rc=$?
					t1=$(date +%s.%N)
					awk -v v="$v" -v c="$name" -v m="$m" -v r="$r" -v a="$t0" -v b="$t1" \
						-v rc="$rc" 'BEGIN { printf "%s %s %s %s %.3f %s\n", v, c, m, r, b - a, rc }' |
						tee -a "$OUT/gen.txt"
				done
			done
		done
	done
}

# compile and run one check: VERSION CASE RANKFILE MODE KIND (rank|tiled|bench)
run_check() {
	local v=$1 name=$2 rank=$3 m=$4 kind=$5 tile=${4//[!0-9]/}
	local w=$OUT/work/$v-$name-$m-$kind
	mkdir -p "$w"
	cp "$OUT/headers/$v/$name-$m.h" "$w/trahrhe_generated.h"
	local cflags="-O1"
	case $kind in
	tiled) cflags="-O1 -DRC_TILED_EXECUTION" ;;
	bench) # untiled: full inversion; tiled: level functions on tile paths
		if ((tile == 0)); then cflags="-O2 -DRC_ROUNDTRIP -DRC_BENCH"; else cflags="-O2 -DRC_BENCH"; fi ;;
	esac
	# shellcheck disable=SC2086
	if ! cc -std=gnu17 -w $cflags -DTRAHRHE_TILE="$tile" -I "$w" -I "$REPO/test/rank" \
		"$REPO/test/rank/$rank" -o "$w/prog" -lm 2>"$w/cc.log"; then
		echo "$v $name $m $kind COMPILE_FAIL"
		return
	fi
	local o rc=0
	if [[ $kind == bench ]]; then
		# separate processes: the closed forms of the native solver vary up to
		# 2x from one process to the next, so the median over runs is reported
		for r in $(seq "${BENCH_RUNS:-5}"); do
			rc=0
			o=$(timeout 900 "$w/prog" 2>"$w/err.log") || rc=$?
			sed "s/^/$v $name $m bench run=$r /" <<<"$o"
			echo "$v $name $m bench run=$r exit=$rc"
		done
	else
		o=$(timeout 900 "$w/prog" 2>"$w/err.log") || rc=$?
		echo "$v $name $m $kind exit=$rc $o"
	fi
}
export -f run_check
export OUT REPO

phase_check() {
	local jobs=()
	for c in "${CASES[@]}"; do
		IFS='|' read -r name rank _dom modes <<<"$c"
		for m in $modes; do
			for v in old new; do
				jobs+=("$v $name $rank $m rank")
				((${m//[!0-9]/} >= 1)) && jobs+=("$v $name $rank $m tiled")
			done
		done
	done
	printf '%s\n' "${jobs[@]}" |
		xargs -P "$(nproc)" -L1 bash -c 'run_check "$@"' _ | sort >"$OUT/check.txt"
	{ grep -c "exit=0 .* 0 failures" "$OUT/check.txt" || true; } | sed 's/$/ checks passed/'
	grep -v "exit=0 .* 0 failures" "$OUT/check.txt" || true
}

phase_bench() {
	: >"$OUT/bench.txt"
	for c in "${CASES[@]}"; do
		IFS='|' read -r name rank _dom modes <<<"$c"
		for m in $modes; do
			for v in old new; do
				run_check "$v" "$name" "$rank" "$m" bench | tee -a "$OUT/bench.txt"
			done
		done
	done
}

phase_chart() {
	python3 "$HERE/chart.py" "$OUT" "$REPO/docs/assets" >"$OUT/tables.md"
	echo "charts: docs/assets/{solver-benchmark,dichotomy-vs-exact}.svg, tables: $OUT/tables.md"
	grep -E "failures|mismatches" "$OUT/tables.md"
}

for p in "${PHASES[@]}"; do
	"phase_$p"
done
