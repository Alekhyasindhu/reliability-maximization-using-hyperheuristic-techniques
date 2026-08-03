# Reliability Maximization using Hyperheuristic Techniques

This repository contains the code, benchmark instances, results, dissertation,
and presentation for alekhyasindhu's project on reliability estimation of
**consecutive-k-out-of-n** systems, in both **linear** and **circular**
topologies, for **unweighted** and **weighted** variants. Each variant is
solved with an exact formula and compared against greedy and hyper-heuristic
construction strategies.

## Repository layout

```
.
├── alekhyasindhu_Presentation.pdf     Project presentation slides
├── dissertation/                 Full dissertation (PDF + LaTeX source)
├── instances/                    Shared unweighted benchmark instances (n = 10..250)
├── linear/                       Unweighted linear system: formula, greedy, greedy-init HH, HH
├── circular/                     Unweighted circular system: formula, greedy, greedy-init HH, HH
├── weighted_linear/               Weighted linear system: formula, greedy, HH variants + benchmark instances + results
└── weighted_circular/             Weighted circular system: formula, greedy, HH variants + benchmark instances (~650) + results
```

Each of `linear/`, `circular/`, `weighted_linear/`, and `weighted_circular/`
follows the same pattern: four C programs implementing

1. **Exact formula** — direct computation of system reliability.
2. **Greedy** — a single construction ordering components by reliability/weight.
3. **Hyper-heuristic (HH)** — a search over low-level heuristics (move-block,
   half-reverse-swap, ruin-recreate) starting from a random initial solution.
4. **Hyper-heuristic with greedy initial solution** — the same search, but
   seeded with the greedy construction instead of a random one.

`weighted_linear/` and `weighted_circular/` additionally include the full
benchmark instance sets (zipped — see below) and scripts (`run_all.sh`,
`mer.sh`) to reproduce the result CSVs; see the README in each of those
folders for details, including a naming caveat worth reading before you
re-run anything.

## Building and running (linear/ and circular/)

Each program takes an instance file and a threshold `k`:

```bash
gcc circular_hh.c -o circular_hh
./circular_hh ../instances/100_1.txt 5
```

Same pattern for the files in `linear/`.

## Building and running (weighted_linear/ and weighted_circular/)

```bash
cd weighted_linear      # or weighted_circular
unzip weighted_instances.zip -d weighted_instances
chmod +x run_all.sh mer.sh
./run_all.sh             # compiles all 4 programs, runs every instance for k = 4..9
./mer.sh                  # merges out1.txt..out4.txt into merged1.csv
```

`weighted_circular` has ~650 benchmark instances, so `run_all.sh` will take a
while there.

## Notes on this repository

- Compiled binaries (`prog`, `prog_*`, object files) are **not** checked in —
  see `.gitignore`. Build them from source as shown above.
- The large `weighted_instances/` folders (up to ~154MB uncompressed) are
  committed as `weighted_instances.zip` to keep the repository lightweight;
  unzip before running the scripts.
- Some of the original `.c` filenames in `weighted_linear/`/`weighted_circular/`
  describe the *opposite* of what the file actually implements (e.g. the file
  called "hyper heuristic approach" is actually the plain greedy method, and
  vice versa). This is called out in the relevant folder READMEs and the
  `run_all.sh` scripts map filenames to outputs correctly based on what the
  code does, not what it's named — please sanity-check this against your own
  notes.

## Known limitation

`formula_implementation.c` in `weighted_linear/` and `weighted_circular/` can
return `-nan` for some larger instances (observed around n = 250 in local
testing) at low k values, likely a numerical overflow/underflow in the exact
formula for larger systems. The heuristic programs are unaffected. This is
pre-existing behavior in the original code, not something introduced by the
packaging changes here — worth a look if you continue this work.

## License

MIT — see [LICENSE](LICENSE).
