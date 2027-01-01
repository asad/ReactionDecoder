# Lin Golden dataset benchmark

Lin et al.'s Golden dataset contains 1,851 curated, atom-mapped reactions. The bundled RDF matches the published file byte for byte (SHA-256 `4e287d49b70791ec30acee6d12babc26a8b7d15bd5730a3a4464e78e43eb74ce`). [Paper](https://doi.org/10.1002/minf.202100138) · [Dataset archive](https://github.com/Laboratoire-de-Chemoinformatique/Reaction_Data_Cleaning/blob/master/data/golden_dataset.zip)

## Scoring

A reaction is balanced when each element has the same count on both sides, ignoring hydrogen. A valid map pairs atoms of the same element one to one and contains at least one pair. A complete map preserves mapped isotopes and covers every heavy atom and wildcard on both sides. All 836 unbalanced inputs received partial maps from both editions.

RDT maps inputs with the reference labels removed. Exact scoring compares the original atom positions. Symmetry-aware scoring requires one consistent alignment that preserves element, isotope, charge, aromatic bond type, tetrahedral stereochemistry and double-bond stereochemistry. Query constraints and other stereo sites stay fixed. The bond-change scorer compares formations, cleavages and order changes and excludes bonds with an unmapped endpoint. RDT Pro uses its own scoring rules.

## RDT v4.2.1

These figures come from the v4.2.1 run with JDK 25, CDK 2.14.1 and SMSD 8.2.1. RDT v4.2.2 uses the same mapping code and dependencies.

| Metric | Balanced (1,015) | Unbalanced (836) | All inputs (1,851) | Complete maps (990) |
| --- | ---: | ---: | ---: | ---: |
| Valid maps | 1,015 / 1,015 (100.00%) | 836 / 836 (100.00%) | 1,851 / 1,851 (100.00%) | — |
| Complete maps | 990 / 1,015 (97.54%) | — | — | — |
| Symmetry-aware whole-map agreement | 738 / 1,015 (72.71%) | 487 / 836 (58.25%) | 1,225 / 1,851 (66.18%) | 738 / 990 (74.55%) |
| Symmetry-aware bond-change agreement | 738 / 1,015 (72.71%) | 490 / 836 (58.61%) | 1,228 / 1,851 (66.34%) | 738 / 990 (74.55%) |
| Exact atom-map agreement | — | — | 481 / 1,851 (25.99%) | 249 / 990 (25.15%) |
| Exact bond-change agreement | — | — | 1,074 / 1,851 (58.02%) | 638 / 990 (64.44%) |

RDT covered 39,761 / 41,320 (96.23%) reference atom pairs at their original positions and matched 31,889 / 41,320 (77.18%).

## RDT Pro

The single-map evaluation on 31 December 2026 returned valid maps for all 1,851 inputs. All 1,015 balanced inputs had complete maps. [RDT Pro in Argo Map](https://tools.bioinceptionlabs.com/map)

| Metric | Balanced, complete (1,015) | Unbalanced, partial (836) | All inputs (1,851) |
| --- | ---: | ---: | ---: |
| Strict whole-map agreement | 981 / 1,015 (96.65%) | — | — |
| Exact core bond-change agreement | 982 / 1,015 (96.75%) | 712 / 836 (85.17%) | 1,694 / 1,851 (91.52%) |
| Reference-core equivalence | 996 / 1,015 (98.13%) | 798 / 836 (95.45%) | 1,794 / 1,851 (96.92%) |
| Reference atom pairs matched | 22,350 / 22,392 (99.81%) | 18,709 / 18,928 (98.84%) | 41,059 / 41,320 (99.37%) |
| Reference bond correspondences matched | 23,786 / 24,012 (99.06%) | — | — |

Strict whole-map agreement is measured on complete maps and includes one invalid reference in the denominator. Exact core bond-change agreement gives zero credit to the 77 inputs with empty reference bond-change sets.

## Published benchmarks

Studies covering RXNMapper, LocalMapper, GraphormerMapper and MAPPA use different selections of Golden reactions and scoring rules. The release archive gives their results and citations alongside earlier RDT evaluations. [Published comparisons](https://github.com/asad/ReactionDecoder/blob/v4.2.2/docs/LIN.md#published-benchmarks) · [Earlier RDT results](https://github.com/asad/ReactionDecoder/blob/v4.2.2/docs/LIN.md#rdt-v420)

## Reproduce the open-source RDT run

Check out v4.2.1 and use JDK 25.

```sh
mvn -P benchmarks '-Dtest=GoldenDatasetBenchmarkTest#benchmarkGoldenDataset' \
  -Dgolden.results=target/lin-rdt.tsv test
```

Use `-Dgolden.balance=balanced` or `-Dgolden.balance=unbalanced` for one group. Use `-Dgolden.skip` and `-Dgolden.max` with a separate output path per range to split the run.

## Score another mapper

Export UTF-8 TSV with columns `case_id`, `status` and `atom_pairs`, ordered from `GOLDEN_1` through `GOLDEN_1851` as in the RDF. Status is `mapped`, `no-map`, `error` or `invalid-map`. Mapped rows use semicolon-separated pairs such as `R:0:0=P:0:1;R:0:1=P:0:0`, with zero-based component and atom positions on each side. Leave the third column empty for cases without a valid map.

```sh
mvn -P benchmarks '-Dtest=GoldenDatasetBenchmarkTest#benchmarkGoldenDataset' \
  -Dgolden.externalMappings=predictions.tsv -Dgolden.results=target/lin-external.tsv test
```
