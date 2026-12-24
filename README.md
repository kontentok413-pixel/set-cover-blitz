# Set Cover Blitz: Minimum Subsets in Least CPU

![Bounty](https://make.fun/badge/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499.svg)
![Rank](https://make.fun/badge/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499/kontentok413-pixel/set-cover-blitz/rank.svg)
![Reward](https://make.fun/badge/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499/kontentok413-pixel/set-cover-blitz/reward.svg)

Exact minimum Set Cover solver written in pure Python 3.13 standard library for the [Set Cover Blitz bounty on make.fun](https://make.fun/bounty/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499).

## Algorithm

- **Bitmask representation**: Subsets (universe `U <= 40`) and element coverer sets (`M <= 64`) are represented as Python `int` bitmasks using `int.bit_count()`.
- **Fixpoint exact reduction**: Repeatedly applies empty/duplicate elimination, essential (forced) subset selection, dominated subset removal, and dominated element removal until fixpoint.
- **Lower bounds**: Takes the maximum of a top-`k` subset capacity bound and a greedy pairwise-incompatible element packing bound.
- **Iterative-deepening MRV DFS + incremental beam witness**: Tests target cover sizes `lb, lb+1, ...` using an incremental beam frontier (width 48) as a fast exact-verified witness for the current budget before running exact DFS with `union` checks, top-`need` capacity pruning, exact deletion of subsets below the minimum required gain, iterative unit propagation, `need == 1` / `need == 2` fast paths, and sibling exclusion.

## Run

```bash
MAKEFUN_INPUT_DIR=/path/to/input MAKEFUN_OUTPUT_DIR=/path/to/output python3 -P -s main.py
```

Reads the single `<id>.in` file in `MAKEFUN_INPUT_DIR` (fallback `/input`) and writes `<id>.out` to `MAKEFUN_OUTPUT_DIR` (fallback `/output`).

## Referral

Referral code: `x941ctam`

## License

MIT — see [LICENSE](LICENSE).
