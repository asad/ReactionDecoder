# Lin Golden dataset benchmark

The Golden dataset from Lin et al. contains 1,851 curated, atom-mapped reactions. The bundled RDF is byte-identical to the authors' published file. [Paper](https://doi.org/10.1002/minf.202100138) · [Dataset archive](https://github.com/Laboratoire-de-Chemoinformatique/Reaction_Data_Cleaning/blob/master/data/golden_dataset.zip)

The RDF SHA-256 is `4e287d49b70791ec30acee6d12babc26a8b7d15bd5730a3a4464e78e43eb74ce`.

## Scoring

The mapper receives each reaction with its reference atom labels removed. The scorer uses component and atom positions in the original structures. It compares bond formations, cleavages and order changes after translating product atom positions through each map. The bond-change score excludes bonds with an unmapped endpoint.

A valid mapping is a non-empty, one-to-one correspondence between atoms of the same element. A complete map covers every non-hydrogen atom and wildcard on both sides and preserves the isotopes of mapped atoms. Exact atom mapping requires the same set of atom pairs. The symmetry-aware score requires one consistent graph alignment for the entire map or bond-change set. It preserves the structures as recorded, including element, isotope, charge, aromatic bond type, tetrahedral stereo and double-bond stereo. Query constraints and other stereo sites retain their recorded positions. Atom-pair rates use all reference pairs.

## RDT v4.2.1

This run used JDK 25, CDK 2.14.1 and SMSD 8.2.1. Completeness is reported on balanced inputs because a one-to-one map cannot cover both sides when the heavy-atom counts differ.

| Metric | Balanced (1,015) | Unbalanced (836) | All inputs (1,851) |
| --- | ---: | ---: | ---: |
| Reactions with a valid map | 1,015 / 1,015 (100.00%) | 836 / 836 (100.00%) | 1,851 / 1,851 (100.00%) |
| Reactions with a complete map | 990 / 1,015 (97.54%) | — | — |
| Symmetry-aware whole-map agreement | 738 / 1,015 (72.71%) | 487 / 836 (58.25%) | 1,225 / 1,851 (66.18%) |
| Symmetry-aware bond-change agreement | 738 / 1,015 (72.71%) | 490 / 836 (58.61%) | 1,228 / 1,851 (66.34%) |

| Agreement measure | All inputs | Complete maps (990) |
| --- | ---: | ---: |
| Exact atom mapping | 481 / 1,851 (25.99%) | 249 / 990 (25.15%) |
| Symmetry-aware whole-map agreement | 1,225 / 1,851 (66.18%) | 738 / 990 (74.55%) |
| Exact bond-change agreement | 1,074 / 1,851 (58.02%) | 638 / 990 (64.44%) |
| Symmetry-aware bond-change agreement | 1,228 / 1,851 (66.34%) | 738 / 990 (74.55%) |

Reference atom pairs at their original positions were covered for 39,761 / 41,320 (96.23%) and matched for 31,889 / 41,320 (77.18%).

## RDT v4.2.0

The open-source mapper was evaluated on JDK 25 with CDK 2.14.1 and SMSD 8.2.1. Completeness is reported on balanced inputs because a one-to-one map cannot cover both sides when the heavy-atom counts differ.

| Metric | Balanced (1,015) | Unbalanced (836) | All inputs (1,851) |
| --- | ---: | ---: | ---: |
| Reactions with a valid map | 1,012 / 1,015 (99.70%) | 836 / 836 (100.00%) | 1,848 / 1,851 (99.84%) |
| Reactions with a complete map | 987 / 1,015 (97.24%) | — | — |
| Symmetry-aware whole-map agreement | 734 / 1,015 (72.32%) | 486 / 836 (58.13%) | 1,220 / 1,851 (65.91%) |
| Symmetry-aware bond-change agreement | 734 / 1,015 (72.32%) | 489 / 836 (58.49%) | 1,223 / 1,851 (66.07%) |

| Agreement measure | All inputs | Complete maps (987) |
| --- | ---: | ---: |
| Exact atom mapping | 480 / 1,851 (25.93%) | 249 / 987 (25.23%) |
| Symmetry-aware whole-map agreement | 1,220 / 1,851 (65.91%) | 734 / 987 (74.37%) |
| Exact bond-change agreement | 1,071 / 1,851 (57.86%) | 636 / 987 (64.44%) |
| Symmetry-aware bond-change agreement | 1,223 / 1,851 (66.07%) | 734 / 987 (74.37%) |

Reference atom pairs at their original positions were covered for 39,699 / 41,320 (96.08%) and matched for 31,859 / 41,320 (77.10%).

## RDT v4.1.0

The v4.1.0 mapper was evaluated on JDK 25 with CDK 2.14.1 and SMSD 8.2.1. The scorer accepted 944 complete maps and 895 partial maps and rejected 12. Both scoring methods use the same predictions.

| Agreement measure | All reactions | Complete maps |
| --- | ---: | ---: |
| Exact atom mapping | 435 / 1,851 (23.50%) | 206 / 944 (21.82%) |
| Symmetry-aware whole-map agreement | 1,113 / 1,851 (60.13%) | 635 / 944 (67.27%) |
| Exact bond-change agreement | 982 / 1,851 (53.05%) | 553 / 944 (58.58%) |
| Symmetry-aware bond-change agreement | 1,116 / 1,851 (60.29%) | 635 / 944 (67.27%) |

| Metric | Result |
| --- | ---: |
| Reactions with a valid map | 1,839 / 1,851 (99.35%) |
| Reference atom pairs covered | 39,349 / 41,320 (95.23%) |
| Reference atom pairs matched | 31,240 / 41,320 (75.61%) |
| Exact molecule correspondence | 1,534 / 1,851 (82.87%) |
| Exact reaction-centre agreement | 1,047 / 1,851 (56.56%) |

## RDT Pro

The single-map evaluation on 31 December 2026 returned valid maps for all 1,851 Lin reactions. All 1,015 balanced inputs received complete maps, and all 836 unbalanced inputs received partial maps.

| Agreement measure | All inputs (1,851) | Complete maps (1,015) |
| --- | ---: | ---: |
| Strict whole-map agreement | — | 981 / 1,015 (96.65%) |
| Exact core bond-change agreement | 1,694 / 1,851 (91.52%) | 982 / 1,015 (96.75%) |
| Reference-core equivalence | 1,794 / 1,851 (96.92%) | 996 / 1,015 (98.13%) |

Strict whole-map agreement is measured on complete maps. Its denominator includes one input with an invalid reference map. Exact core bond-change agreement gives zero credit to the 77 inputs with empty reference bond-change sets.

| RDT Pro metric | Balanced (1,015 reactions) | Unbalanced (836 reactions) |
| --- | ---: | ---: |
| Exact core bond-change agreement | 982 / 1,015 (96.75%) | 712 / 836 (85.17%) |
| Reference-core equivalence | 996 / 1,015 (98.13%) | 798 / 836 (95.45%) |
| Reference atom pairs matched | 22,350 / 22,392 (99.81%) | 18,709 / 18,928 (98.84%) |

Overall, RDT Pro matched 41,059 / 41,320 (99.37%) reference atom pairs. On complete maps it matched 23,786 / 24,012 (99.06%) reference bond correspondences.

## Earlier RDT Pro evaluation

These earlier figures were reported alongside the RDT v4.2.1 benchmark.

RDT Pro evaluated all 1,851 reactions with its symmetry-aware scorer. It returned 1,014 complete maps and 836 partial maps and declined one reaction. A complete map covers all heavy atoms and wildcard sites in the evaluated reaction. Hydrogen labels are optional.

| Agreement measure | All reactions | Complete maps |
| --- | ---: | ---: |
| Symmetry-aware whole-map agreement | Assessed on complete maps | 975 / 1,014 (96.15%) |
| Exact symmetry-aware bond-change agreement | 1,678 / 1,851 (90.65%) | 976 / 1,014 (96.25%) |
| Reference-core equivalence | 1,785 / 1,851 (96.43%) | 991 / 1,014 (97.73%) |

Both all-reaction agreement rates include the declined reaction in the denominator. The scorer assesses partial maps on their mapped core. An exact complete map was returned for 975 of all 1,851 inputs (52.67%).

| Metric | Result |
| --- | ---: |
| Reactions with a valid map | 1,850 / 1,851 (99.95%) |
| Reference atom-pair recall on returned maps | 41,025 / 41,305 (99.32%) |
| Reference bond correspondences matched on complete maps | 23,750 / 23,996 (98.97%) |
| Conserved-core agreement on partial maps | 794 / 836 (94.98%) |

## Results by heavy-atom balance

See the [v4.2.1 table](#rdt-v421) for the updated open-source results.

A reaction is heavy-atom balanced when the original reactant and product sides have the same atom counts by element, ignoring hydrogen. The cohort sizes include failed mappings.

A complete one-to-one map requires balance. Each edition returned a valid partial map for all 836 unbalanced inputs. The total valid-map rate counts complete and partial maps across all 1,851 inputs.

| RDT v4.1.0 metric | Balanced (1,015 reactions) | Unbalanced (836 reactions) |
| --- | ---: | ---: |
| Reactions with a valid map | 1,003 (98.82%) | 836 (100%) |
| Reactions with a complete map | 944 (93.00%) | 0 (0.00%) |
| Exact atom mapping | 206 (20.30%) | 229 (27.39%) |
| Exact bond-change agreement | 553 (54.48%) | 429 (51.32%) |
| Symmetry-aware whole-map agreement | 635 (62.56%) | 478 (57.18%) |
| Symmetry-aware bond-change agreement | 635 (62.56%) | 481 (57.54%) |

| Earlier RDT Pro metric | Balanced (1,015 reactions) | Unbalanced (836 reactions) |
| --- | ---: | ---: |
| Reactions with a valid map | 1,014 (99.90%) | 836 (100%) |
| Reactions with a complete map | 1,014 (99.90%) | 0 (0.00%) |
| Exact symmetry-aware bond-change agreement | 976 (96.16%) | 702 (83.97%) |
| Reference-core equivalence | 991 (97.64%) | 794 (94.98%) |

## Published benchmarks

Grandjean et al. (October 2026) compare single mappings using symmetry-aware reaction-graph agreement on 1,758 curated Golden reactions. [Digital Discovery, Table 1](https://doi.org/10.1039/d6dd00425c)

| Mapper | Reaction-graph agreement |
| --- | ---: |
| RXNMapper-v2 | 89.12% |
| LocalMapper | 89.02% |
| RXNMapper-P | 88.23% |
| RXNMapper | 86.42% |

Zou et al. (November 2026 preprint) test whether the reference is present in each mapper’s output for all 1,851 Golden reactions. MAPPA returns families of mappings and SLAP can return multiple candidates. [MAPPA, Table 4](https://arxiv.org/html/2611.25052v1#S5.T4) · [Comparator versions](https://github.com/yunhzou/MAPPA-AAM/blob/main/reports/golden_competitors_20260908/README.md)

| Mapper | Output | Reference recovery |
| --- | --- | ---: |
| MAPPA, one seed | Mapping families | 99.03% |
| MAPPA, ten seeds | Mapping families | 99.51% |
| SLAP, default binary search | Candidates | 85.95% |
| LocalMapper 0.1.5 | Single mapping | 86.71% |
| Chython 2.18 | Single mapping | 84.33% |
| RXNMapper 0.4.3 | Single mapping | 83.58% |
| RDT v4.0.0 | Single mapping | 55.65% |
| Indigo 1.46.0 | Single mapping | 37.39% |

### Further studies on the Golden dataset

- Lin et al. (2022) compare condensed graphs of reaction for RXNMapper, RDTool, ChemAxon, Indigo and NameRXN on the original set. The paper lists the original and optimised RDTool as distinct versions. [Molecular Informatics, Table 1](https://doi.org/10.1002/minf.202100138)
- Chen et al. (2024) evaluate LocalMapper, RXNMapper and GraphormerMapper on 1,758 curated Golden reactions. [Nature Communications, Table 2](https://doi.org/10.1038/s41467-024-46364-y)
- Astero and Rousu (2025) report symmetry-aware whole-reaction agreement for SAMMNet and RXNMapper on the Golden dataset. [Journal of Cheminformatics](https://doi.org/10.1186/s13321-025-01030-3)
- Phan et al. (2026) report Golden results for RXNMapper, Graphormer, LocalMapper and RDTool under the SynRXN evaluation. [Scientific Data, Table 5](https://doi.org/10.1038/s41597-026-07260-w)

## Reproduce the open-source RDT run

Check out the release you want to reproduce and run the Lin benchmark with JDK 25.

```sh
mvn -P benchmarks '-Dtest=GoldenDatasetBenchmarkTest#benchmarkGoldenDataset' \
  -Dgolden.results=target/lin-rdt.tsv test
```

Use `-Dgolden.balance=balanced` or `-Dgolden.balance=unbalanced` to score
one heavy-atom balance group. To split the dataset across JVMs, set
`-Dgolden.skip` and `-Dgolden.max` for each range and use a separate TSV
output path for each run.

## Score another mapper

Export UTF-8 TSV with the columns `case_id`, `status` and `atom_pairs`. Use `GOLDEN_1` through `GOLDEN_1851` in RDF order. The status is `mapped`, `no-map`, `error` or `invalid-map`. Mapped rows contain semicolon-separated pairs such as `R:0:0=P:0:1;R:0:1=P:0:0`. Component and atom positions are zero-based within each reaction side. Use an empty third column when a case has no valid mapping.

```sh
mvn -P benchmarks '-Dtest=GoldenDatasetBenchmarkTest#benchmarkGoldenDataset' \
  -Dgolden.externalMappings=predictions.tsv -Dgolden.results=target/lin-external.tsv test
```
