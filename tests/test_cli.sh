#!/usr/bin/env bash
# Command-line tests: argument validation, output files, genotype-file input.
# Usage: tests/test_cli.sh ./evonet
set -u
BIN=$(realpath "$1")
T=$(mktemp -d)
trap 'rm -rf "$T"' EXIT
cd "$T"
fail=0; n=0

ok()   { n=$((n+1)); if "$@" >/dev/null 2>&1; then :; else echo "FAIL (should succeed): $*"; fail=$((fail+1)); fi; }
bad()  { n=$((n+1)); if "$@" >/dev/null 2>&1; then echo "FAIL (should be rejected): $*"; fail=$((fail+1)); fi; }
check(){ n=$((n+1)); if eval "$1"; then :; else echo "FAIL: $2"; fail=$((fail+1)); fi; }

# rejected input
bad "$BIN" -bogus 1
bad "$BIN" -n 0
bad "$BIN" -n 17
bad "$BIN" -N
bad "$BIN" -N 10x
bad "$BIN" -selection 2
bad "$BIN" -target 1111 -n 10
bad "$BIN" -target 1111111112 -n 10
bad "$BIN" -target_ones 3 -target 1110000000
bad "$BIN" -key_genes 11 -n 10
bad "$BIN" -s 0
bad "$BIN" -bits 5 -init_range 0 64
bad "$BIN" -init_file does_not_exist.txt
bad "$BIN" -model direct -init_file x.txt
bad "$BIN" -init_pheno 0000000000
bad "$BIN" -null_walk 100
bad "$BIN" -neigh2 100
bad "$BIN" -neigh 5 -neigh2 -1
bad "$BIN" -shift 10 11
bad "$BIN" -shift 0 1
bad "$BIN" -shift_start 5
bad "$BIN" -lineage -1
bad "$BIN" -lineage_out 10
bad "$BIN" -trans 0
bad "$BIN" -trans 1 -shift 10 2
bad "$BIN" -trans 1 -cycle mean
bad "$BIN" -trans 1 -selection 0
bad "$BIN" -eN 10 5 -eN 10 6

# a normal run writes all files
ok "$BIN" -N 50 -generations 20 -freq 5 -dump_freq 10 -rob 1 -seed 3 -out run
check '[ -s run.stats.tsv ] && [ -s run.pop.tsv ] && [ -s run.info.txt ]' "output files written"
check '[ "$(wc -l < run.stats.tsv)" -eq 6 ]' "stats lines for gens 0,5,10,15,20 + header"
check '[ "$(wc -l < run.pop.tsv)" -eq 151 ]' "population dump for gens 0,10,20 (3 x 50 + header)"
check 'grep -q "^final_generation	20$" run.info.txt' "final generation recorded"
check 'grep -q "^seed	3$" run.info.txt' "seed recorded"
check 'awk -F"\t" "NR==1{for(i=1;i<=NF;i++) if(\$i==\"rob_same_topology\") c=i} NR>1{if(!(\$c>=0 && \$c<=1)) bad=1} END{exit !(c && !bad)}" run.stats.tsv' "rob_same_topology is a fraction with -rob"
ok "$BIN" -N 20 -generations 2 -seed 3 -out norob
check 'awk -F"\t" "NR==1{for(i=1;i<=NF;i++) if(\$i==\"rob_same_topology\") c=i} NR>1{if(\$c!=\"NA\") bad=1} END{exit !(c && !bad)}" norob.stats.tsv' "rob_same_topology is NA without -rob"

# same seed -> same output; no seed -> recorded seed reproduces the run
ok "$BIN" -N 50 -generations 20 -seed 3 -out run2 -dump_freq 10 -rob 1 -freq 5
check 'cmp -s run.stats.tsv run2.stats.tsv && cmp -s run.pop.tsv run2.pop.tsv' "reproducible with -seed"
ok "$BIN" -N 30 -generations 10 -out auto
S=$(awk -F'\t' '$1=="seed"{print $2}' auto.info.txt)
ok "$BIN" -N 30 -generations 10 -out auto2 -seed "$S"
check 'cmp -s auto.stats.tsv auto2.stats.tsv' "recorded seed reproduces a run"

# transmission output: complete, and it does not change the evolutionary run
ok "$BIN" -N 50 -generations 40 -freq 10 -seed 3 -recomb 0.5 -lineage 10 -out plain
ok "$BIN" -N 50 -generations 40 -freq 10 -seed 3 -recomb 0.5 -lineage 10 -lineage_out 20 -trans 11 -out tr
check 'cmp -s plain.stats.tsv tr.stats.tsv' "-lineage_out and -trans leave the run unchanged"
check '[ "$(wc -l < tr.lineage.tsv)" -eq 201 ]' "lineage table: cohorts 0,10,20,30 (4 x 50 + header)"
check 'awk -F"\t" "\$1==\"clonal\"{n+=\$4} \$1==\"recombinant\"{n+=\$4/2} END{exit n!=1500}" tr.trans.tsv' "30 generations x 50 offspring counted"

# genotype file: too few individuals is an error, enough works, and is used verbatim
printf '# comment\n3 0 0 3 0 0\n\n3 0 0 3 0 0\n' > g.txt
bad "$BIN" -n 3 -N 3 -init_file g.txt -out g
ok "$BIN" -n 3 -N 2 -init_file g.txt -out g -generations 0 -dump_freq 1 -bits 4
check 'awk -F"\t" "NR>1 && \$12 != \"100\" {exit 1}" g.pop.tsv' "file genotypes develop to the expected phenotype 100"
printf '3 0 0 3 0 99\n' > g2.txt
bad "$BIN" -n 3 -N 1 -init_file g2.txt -bits 4
printf '3 0 0 3 0\n' > g3.txt
bad "$BIN" -n 3 -N 1 -init_file g3.txt

# target stopping with extra generations
ok "$BIN" -model direct -N 100 -mu 0.05 -generations 100000 -target_fitness 0.9 -extra_gens 25 -seed 2 -out stop
check 'awk -F"\t" "\$1==\"final_generation\" && \$2 < 100000 {f=1} END{exit !f}" stop.info.txt' "stops after reaching target"

echo "$n CLI checks, $fail failures"
exit $((fail > 0))
