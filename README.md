# Futoshiki Blitz Solver

![make.fun competition](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989.svg)
![rank](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/Gyokuen01/futoshiki-blitz-solver/rank.svg)
![reward](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/Gyokuen01/futoshiki-blitz-solver/reward.svg)

Entry for the [Futoshiki Blitz: Fastest Inequality Grid Solver](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)
competition on [make.fun](https://make.fun).

`main.py` (Python 3.13, standard library only) reads a batch of
Futoshiki puzzles from the single `.in` file in the input directory
(`MAKEFUN_INPUT_DIR`, falling back to `/input`) and writes the solved
grids to the matching `.out` file in the output directory
(`MAKEFUN_OUTPUT_DIR`, falling back to `/output`). With no input
directory present it reads standard input and writes standard output,
so the public sample can be checked by hand.

## How it solves

- Each cell keeps a bitmask of its possible values.
- The longest inequality chain ending and starting at a cell trims
  its mask from both ends before the search starts.
- A work stack propagates every shrink: a settled value leaves its
  row and column, and each inequality pushes its bound through the
  other cell, so bounds travel through empty cells.
- A hidden-single sweep assigns any value that fits in only one cell
  of a row or column.
- Branching picks the open cell with the fewest candidates (ties go
  to the most constrained cell) and tries values smallest first.

The solver is deterministic: the same input always produces the same
output bytes.
