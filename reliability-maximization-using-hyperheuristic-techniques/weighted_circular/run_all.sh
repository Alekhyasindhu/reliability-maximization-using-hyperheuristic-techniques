#!/bin/bash
# Compiles all four reliability-estimation programs and runs each of them
# against every instance in weighted_instances/, for k = 4..9.
#
# Usage:
#   unzip weighted_instances.zip -d weighted_instances
#   chmod +x run_all.sh
#   ./run_all.sh
#
# Output:
#   out1.txt  <- formula_implementation.c              (exact/formula reliability)
#   out2.txt  <- random_initial_solution.c              (hyper-heuristic search, random initial solution)
#   out3.txt  <- Hyper_heuristic_approach.c              (greedy construction only)
#   out4.txt  <- hyper_heuristic_with_greedy_as_initialsoln.c (hyper-heuristic search, greedy initial solution)
#
# NOTE ON FILE NAMES: two of the source files are named in a way that is the
# reverse of what they actually do -- hyper_heuristic_approach.c only builds a
# single greedy solution and stops, while random_initial_solution.c runs the
# full hyper-heuristic search (move-block / half-reverse-swap / ruin-recreate)
# starting from a random initial solution. The mapping above reflects what the
# code actually does, inferred from reading main() in each file, and matches
# the "form,HH,Greedy,g_inisol" column order in merged1.csv / mer.sh. Please
# double check this against your own records before trusting the labels.

set -e

INPUT_DIR="./weighted_instances"
if [ ! -d "$INPUT_DIR" ]; then
    echo "weighted_instances/ not found - unzipping weighted_instances.zip"
    unzip -q weighted_instances.zip -d weighted_instances
fi

declare -a SOURCES=("formula_implementation.c" "random_initial_solution.c" "Hyper_heuristic_approach.c" "hyper_heuristic_with_greedy_as_initialsoln.c")
declare -a OUTFILES=("out1.txt" "out2.txt" "out3.txt" "out4.txt")

for idx in 0 1 2 3; do
    SRC="${SOURCES[$idx]}"
    OUTFILE="${OUTFILES[$idx]}"
    BIN="./prog_$((idx+1))"

    echo "Compiling $SRC -> $BIN"
    gcc "$SRC" -o "$BIN" -lm

    > "$OUTFILE"
    for K in {4..9}
    do
        while IFS= read -r file
        do
            instance=$(basename "$file" .txt)
            rel=$("$BIN" "$file" "$K")
            echo "${instance},${rel}" >> "$OUTFILE"
        done < <(find "$INPUT_DIR" -name "*.txt" | sort -V)

        echo "Saved " >> "$OUTFILE"
    done

    echo "All runs completed." >> "$OUTFILE"
    echo "Output saved in $OUTFILE"
    rm -f "$BIN"
done

echo "Done. Run ./mer.sh to merge all four outputs into merged1.csv"
