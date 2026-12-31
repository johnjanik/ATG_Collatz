# Changing companions on Collatz histories

The note develops a local test for a switch of qualifying partners on page 5,
a simultaneous common-neighbor theorem on page 6 and a stronger result for
repeated turnover on pages 12–13. The latter uses the threshold that at least
half of the later neighbors are new. It includes complete replacement. The
asymptotic estimates take as inputs earlier results at [project revision
f2490c8](https://github.com/johnjanik/ATG_Collatz/tree/f2490c855af23893aa3467c5163873652dce952a).
The note gives necessary structure and an open counting problem. It does
not prove exponential decay or settle the Collatz conjecture.

## Reproduce

Use a shell in this directory. Leave C++ and Python assertions enabled.
The numerical work requires Python 3, GNU Make, a C++17 compiler with
unsigned 128-bit support and the GMP C++ development libraries. The
paper also uses pdfLaTeX, the TeX Live packages named in switching.tex
and ReportLab with its bundled Vera fonts for the diagram.

```sh
make check
make reproduce
make paper
```

The first command checks the supplied tables, bounds and examples. The
second regenerates the four census files in place, then checks them. The
third writes build/switching.pdf. The figure can be regenerated separately
with python3 diagram.py. To compare the exact sums of starts, middle
integers and terminal integers with the earlier project, optionally run

```sh
python3 verify.py /path/to/ATG_Collatz
```

The program reads data/sparse_parity_populations.csv from that checkout.
No connection to GitHub is needed for the standalone tests. The programs
are sized for the seven specified shells, including fixed width integers,
powers and arrays. A larger range requires a new width and capacity audit.

## Interpretation and files

All queries are zero-based in the continuation after 2m shortcut steps.
Every eligible start votes once in its state. Only after forming states
on all of S do we count high anchors. The arithmetic uses the shortcut
map and continues through 1. At these lengths every active state marks
automatically and every nonempty window has one query. These finite counts
therefore concern raw companions only. They do not measure qualifying
edges, within-window turnover or the asymptotic estimates.

- plan.md records the local forecast before the census. Its SHA-256 is
  7b390001c73bfb7a15448b24a61556480e4ed1fe4d7bf8bb03ef41ef713dcfec.
  It was not externally registered. The forecast failed.
- switch.cpp generates census.txt and runs.csv. The former records the
  largest initial state and the automatic threshold check. The latter
  counts high anchors admitting a run at least as long as indicated.
  In a run the nonempty raw partner sets are pairwise disjoint.
  The last two fields identify a longest witness, or 0 and -1 when absent.
- controls.cpp independently enumerates the shells and computes phases by
  recurrence. It writes controls.csv and examples.csv. These controls were
  chosen after seeing the main result. All control tests require active
  states of size at least 20.
- In controls.csv, single counts starts voting odd above 55% with a partner,
  and twice_any_spacing asks for two such queries anywhere. Remaining event
  counts use adjacent queries. The skew columns require strictly over 55%
  odd votes twice. An odd suffix on a column requires the anchor to vote odd
  twice and any permits either bit. Neighbors requires partners at both
  queries. Switch additionally requires disjoint partner sets. Majority
  requires strictly above 50% twice. The last four fields record the greatest
  smaller share among odd switches and a witness. The sums marked hex are
  hexadecimal. Event counts count distinct high starts once per column.
- examples.csv includes every qualifying observation for the single column
  and the two rows of the weaker switch on page 4. Here u is the weight at
  2m and the other fields describe the companion. The observations use the
  raw relation only. verify.py enumerates every shell lift of each listed
  prefix, checks partner uniqueness, verifies the two example pairs and
  compares both counting implementations.
- switching.tex is the note source. diagram.py draws the schematic on
  page 1. The diagram is illustrative.
