# IT 388 Prime Knots

Generates and proves every prime knot with up to 14 crossings using Regina, and checks
every one against Burton's published tables. MPI splits the work across nodes and OpenMP
splits it across the cores of each node.

## How it works

`census N` does five steps for every crossing number from 3 to N:

1. **Generate**: plantri lists the graphs, `flype_canonical` keeps one per flype class,
   and `switch_crossings` makes the non-alternating diagrams. Each rank takes an equal
   share of the graphs.
2. **Remove duplicates**: each knot is sent to the rank that owns its complement
   signature, and diagrams with the same signature are merged.
3. **Split by invariants**: knots are grouped by Jones polynomial, then by cover
   homology (index 3 to 7). Knots left alone in a group are proven different from all others.
4. **Prove hyperbolic**: a strict angle structure proves a knot is hyperbolic, so prime.
5. **Non-hyperbolic**: torus knots and satellites are recognised; unknots, composites
   and diagrams of smaller knots are dropped.

Rank 0 prints progress after each step, then the counts next to the known table, and
writes these files next to the `--csv` file:

| File | Contents |
|---|---|
| `timing.csv` | one line per run: crossings, ranks, threads, time per step, match |
| `funnel_N.csv` | how many knots each function removed or proved, per crossing number |
| `examples_N.txt` | a few example diagrams for each step |
| `knots_N/` | every proven knot, used by `compare` |

## On Expanse

Setup, once (about 30 minutes on a login node):

```bash
git clone https://github.com/JakeClouse/IT388_Prime_Knots.git
cd IT388_Prime_Knots
bash scripts/setup_expanse.sh
```

This installs plantri, Regina 7.4.1 and Burton's published knot tables under
`$HOME/knots` and builds `census` and `compare` in `build/`.

Quick test (about 5 minutes on 16 cores of the shared partition):

```bash
sbatch --account=YOUR_ACCOUNT scripts/test.sb
```

Run everything:

```bash
bash scripts/run_all.sh YOUR_ACCOUNT
```

| Job | Output folder |
|---|---|
| `census14.sb`: final census up to 14 crossings, 1 node | `results/final/` |
| `compare.sb`: checks every final knot against Burton's tables | `knots-compare.*.out` |
| `scaling_1node.sb`: 11 to 13 crossings on 1 to 128 cores | `results/scaling_1node/` |
| `scaling_nodes.sb`: 14 crossings on 1, 2 and 4 nodes | `results/nodes_1/`, `nodes_2/`, `nodes_4/` |

## Graphs and pictures

Copy the `results/` folder to your own computer, then:

```bash
pip install snappy matplotlib
python3 scripts/plot.py results/plots/one_node results/scaling_1node/timing.csv
python3 scripts/plot.py results/plots/nodes results/nodes_*/timing.csv
python3 scripts/draw_examples.py results/final/examples_14.txt
python3 scripts/draw_3d.py results/final/examples_14.txt
```

`plot.py` prints speedup and efficiency and draws time, speedup, efficiency and
time-per-step graphs. Runs whose counts did not match are left out. The drawings go in
`results/final/examples_14/` (2D) and `results/final/examples_14_3d/` (3D).

## Unit tests

```bash
source scripts/env.sh
cd build && ctest --output-on-failure
```
