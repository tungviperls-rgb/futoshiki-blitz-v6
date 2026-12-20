[![make.fun · u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)
[![rank](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/tungviperls-rgb/futoshiki-blitz-v6/rank.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)
[![reward](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/tungviperls-rgb/futoshiki-blitz-v6/reward.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)

# Futoshiki Blitz v6

Fast Futoshiki solver (Python 3, standard library only) for the
[make.fun bounty](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989).

Candidate bitmasks per cell with singleton peer elimination, one-sided
inequality bound propagation (a risen minimum only floors greater
neighbours, a fallen maximum only caps lesser neighbours), and hidden
singles over dirty units tracked as a unit bitmask. Static longest-chain
bounds from the inequality DAG seed the masks; search is MRV with
middle-out value ordering.

## Run it

```sh
python3 main.py < input.txt
```

Reads every `*.in` file from `$MAKEFUN_INPUT_DIR` (default `/input`) and
writes the matching `*.out` file to `$MAKEFUN_OUTPUT_DIR` (default
`/output`); with no input files it reads stdin and writes stdout.
