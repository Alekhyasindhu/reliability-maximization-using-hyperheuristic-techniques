# weighted_linear

Reliability estimation for **weighted linear** systems, comparing an exact
formula against three heuristic/hyper-heuristic construction strategies.

## Contents

| File | Role |
|---|---|
| `formula_implementation.c` | Exact/formula-based reliability calculation (baseline "form" values). |
| `random_initial_solution.c` | Hyper-heuristic search (move-block, half-reverse-swap, ruin-recreate) starting from a **random** initial solution. Produces the "HH" values. |
| `hyper_heuristic_approach.c` | Builds a single **greedy** arrangement (sorted by reliability/weight, alternate placement) and stops — no search. Produces the "Greedy" values. |
| `hyper_heuristic_with_greedy_as_initialsoln.c` | Hyper-heuristic search starting from a **greedy** initial solution. Produces the "g_inisol" values. |
| `weighted_instances.zip` | Benchmark instance files (unzip to `weighted_instances/` before running). |
| `run_all.sh` | Compiles and runs all four programs above over every instance for k = 4..9, writing `out1.txt`–`out4.txt`. |
| `mer.sh` | Merges `out1.txt`–`out4.txt` into `merged1.csv` (columns: `instance,form,HH,Greedy,g_inisol`). |
| `out1.txt`–`out4.txt`, `merged1.csv` | Pre-computed results included from the original run. |
| `weighted_linear_results.pdf` | Write-up of the results. |

> **Note on naming:** `hyper_heuristic_approach.c` and `random_initial_solution.c`
> are named the opposite of what they actually do — the former is the plain
> greedy construction, the latter runs the full hyper-heuristic search. This
> was inferred from reading each file's `main()`; `run_all.sh` maps them
> correctly to match the `form,HH,Greedy,g_inisol` columns in `merged1.csv`,
> but it's worth double-checking against your own notes.

## Running

```bash
unzip weighted_instances.zip -d weighted_instances
chmod +x run_all.sh mer.sh
./run_all.sh
./mer.sh
```
