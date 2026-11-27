# Contributing

## Building and testing

```sh
make            # library and command
make test       # unit tests, then command-line tests
build/run_tests boolean     # only unit tests whose names contain "boolean"
python3 tests/cli_test.py build/solidmesh compare   # only matching command tests
```

The build must stay warning-free with `-Wall -Wextra -Wpedantic` on GCC 11
and newer. Keep `-ffp-contract=off`; the predicates are only exact with one
rounding per operation.

## Ground rules

- **No dependencies.** The library and command use the C++17 standard
  library only. Test and helper scripts use the Python standard library only
  and must run on Python 3.9.
- **Deterministic.** No hash-order iteration in anything that affects
  output, no wall-clock seeds, no threads. The same input must give the same
  bytes.
- **Exact decisions.** Any branch on geometry goes through the predicates in
  `predicates.hpp` or a test built on them. Tolerances belong in reporting
  (for example `compare` limits), not in topology.
- **Refuse, do not guess.** When an operation meets a configuration it does
  not handle, throw `Error(Degenerate)` with a message that says where.
- **Library code does not print.** Report through return values, report
  structs and exceptions. The command decides what to show.

## Tests

Every change comes with tests that check against an answer known
independently of the code: a closed-form volume, a brute-force search, a
big-integer determinant, an identity such as inclusion-exclusion, or a file
read by `tools/meshstat.py`. Compare floating-point results with a stated
tolerance and say in a comment where the expected value comes from.

The whole suite must finish in well under a minute on one core.

## Style

- Four-space indentation, 120 columns, braces on the same line.
- `snake_case` for functions and variables, `PascalCase` for types.
- Comments explain why; names explain what.
- Plain ASCII in source and documentation.
