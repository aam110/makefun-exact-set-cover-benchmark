# Exact Set Cover Benchmark (Python)

Exact minimum set cover for batches of up to 64 instances (universe up to
40 elements, up to 64 subsets), solved to proven optimality as fast as
possible in pure Python.

The solver represents subsets as integer bitmasks, drops dominated subsets,
and renumbers elements by ascending degree. Dual-feasible element weights
are computed by water-filling (raise all active weights at a rate
proportional to degree until a subset is tight, freeze its elements, and
continue), giving a strong fractional lower bound; a greedy cover improved
by local search (redundant-subset removal and 2-for-1 swaps) gives the
upper bound. An IDA*-style search then tries to cover with the lower bound
many subsets, then one more, and so on. Each node is pruned by an adjusted
weight bound (uncovered weights greedily re-raised into the slack freed by
covered elements, with subset loads packed as 16-bit blocks in one big
integer), a packing bound, and a transposition memo; branching picks a
rarest uncovered element and skips candidates dominated on the uncovered
elements.

Competition: https://make.fun/c/u-luna-dev-exact-set-cover-benchmark-python-1efc1918

![competition](https://make.fun/badge/u-luna-dev-exact-set-cover-benchmark-python-1efc1918.svg)
![rank](https://make.fun/badge/u-luna-dev-exact-set-cover-benchmark-python-1efc1918/aam110/makefun-exact-set-cover-benchmark/rank.svg)
![reward](https://make.fun/badge/u-luna-dev-exact-set-cover-benchmark-python-1efc1918/aam110/makefun-exact-set-cover-benchmark/reward.svg)
