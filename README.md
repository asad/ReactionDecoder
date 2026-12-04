<p align="center">
  <img src="docs/images/rdt-logo.svg" alt="Reaction Decoder Tool logo" width="360">
</p>

# Reaction Decoder Tool (RDT) v4.1.0

RDT is an open-source tool for mapping reactant atoms to product atoms, identifying bond and stereochemistry changes, and comparing reaction fingerprints.

## Quick start

Build with JDK 25 and Maven. [Download a release](https://github.com/asad/ReactionDecoder/releases)

```sh
mvn -P local package
java -jar target/rdt-4.1.0-jar-with-dependencies.jar --help
```

Maven coordinates are `com.bioinceptionlabs:rdt:4.1.0`. This version uses CDK 2.14.1 and SMSD 8.2.1. [Build configuration](pom.xml)

## Command line

Run these examples from the repository root. RDT writes reports to the working directory.

### Map a reaction from SMILES

```sh
java -Djava.awt.headless=true -jar target/rdt-4.1.0-jar-with-dependencies.jar \
  -j AAM -Q SMI -q 'CC(=O)O.OCC>>CC(=O)OCC.O' -f TEXT -g
```

### Draw bond changes from an existing atom map

The example draws the acetylation of salicylic acid. Conserved fragments keep their colour. Peach marks bond cleavage, green marks bond formation, and atom labels use element colours.

```sh
reactants='[CH3:1][C:2](=[O:3])[O:4][C:5](=[O:6])[CH3:7].[OH:8][c:9]1[cH:10][cH:11][cH:12][cH:13][c:14]1[C:15](=[O:16])[OH:17]'
products='[CH3:7][C:5](=[O:6])[O:8][c:9]1[cH:10][cH:11][cH:12][cH:13][c:14]1[C:15](=[O:16])[OH:17].[CH3:1][C:2](=[O:3])[OH:4]'
java -Djava.awt.headless=true -jar target/rdt-4.1.0-jar-with-dependencies.jar \
  -j ANNOTATE -Q SMI -q "$reactants>>$products" -u -f XML -g
```

![Acetylation of salicylic acid with shared fragment tints and coloured bond changes](docs/images/reaction-depiction.png)

`-u` uses the supplied atom map. `-g` writes the depicted reaction to `ECBLAST_smiles_ANNONATE.png` next to the report.

### Compare mapped RXN files

```sh
java -jar target/rdt-4.1.0-jar-with-dependencies.jar \
  -j COMPARE -Q RXN -q docs/examples/ReactionDecoder_mapped.rxn \
  -T RXN -t docs/examples/ReactionDecoder_mapped.rxn -u -f BOTH
```

Pass the second RXN file with `-t`. Omit `-u` to compute fresh mappings. Add `-g` to draw both reaction centres.

## Java API

Use `RDT.map` for reaction SMILES and `RDT.compare` for bond-change fingerprint similarity.

```java
import com.bioinceptionlabs.reactionblast.api.RDT;
import com.bioinceptionlabs.reactionblast.api.ReactionResult;

public class Example {
    public static void main(String[] args) {
        ReactionResult result = RDT.map("CC(=O)O.OCC>>CC(=O)OCC.O");

        System.out.println(result.getMappedSmiles());
        System.out.println(result.getTotalBondChanges());
        System.out.println(result.getFormedCleavedBonds());
        System.out.println(result.getOrderChangedBonds());
    }
}
```

Use `ReactionMechanismTool` to control mapping options or inspect the selected solution. It accepts CDK's `IReaction` and RDT's `ReactionGraph` interface. [Mapping API](src/main/java/com/bioinceptionlabs/reactionblast/mechanism/ReactionMechanismTool.java) · [Reaction graph](src/main/java/com/bioinceptionlabs/reactionblast/model/ReactionGraph.java) · [CDK adapter](src/main/java/com/bioinceptionlabs/reactionblast/cdk/CDKToolkit.java)

### Migrating from earlier releases

Update imports from `uk.ac.ebi` to `com.bioinceptionlabs` for the `aamtool` and `reactionblast` packages.

`Substructure.getLastSearchResult()` now returns `Substructure.SubstructureResult`.

## Tests and benchmarks

| Command | Runs |
| --- | --- |
| `mvn test` | Fast regression tests |
| `mvn -P full-tests test` | Fast and extended regression tests |
| `mvn -P benchmarks test` | Benchmarks |

To generate PNGs during tests, pass `-Drdt.generate.test.images=true`.

For the USPTO-50K benchmark, pass `-Duspto.csv=/path/to/remapped_USPTO_50K.csv` if the CSV is outside `test_data/`.

### Lin Golden dataset

Both editions were evaluated on the 1,851 original reactions from Lin et al. Of these, 1,015 have equal atom counts by element on both sides when hydrogen is ignored, and 836 are unbalanced. A complete map pairs every heavy atom and wildcard site on both sides.

| | Open-source RDT v4.1.0 | Proprietary RDT Pro [\*](#rdt-pro) |
| --- | --- | --- |
| Access | [Local JAR and Java API](#quick-start) | [Web mapper][rdt-pro] |
| Complete maps on balanced inputs | 944 / 1,015 (93.00%) | 1,014 / 1,015 (99.90%) |
| Valid partial maps on balanced inputs | 59 / 1,015 (5.81%) | 0 / 1,015 (0.00%) |
| Valid partial maps on unbalanced inputs | 836 / 836 (100%) | 836 / 836 (100%) |
| Total valid maps across all inputs | 1,839 / 1,851 (99.35%) | 1,850 / 1,851 (99.95%) |

#### Agreement with the Lin reference

RDT scores predictions at original atom positions and under symmetry-equivalent graph alignment. RDT Pro uses its own symmetry-aware scorer. Bond-change agreement counts reactions whose entire scored set of changes agrees with the reference. For partial maps, RDT excludes bonds with an unmapped endpoint, and RDT Pro scores the mapped core. Each complete-map row uses the subset returned by that edition. A dash marks an unreported result.

| Measure | Open-source RDT v4.1.0 | Proprietary RDT Pro |
| --- | ---: | ---: |
| Symmetry-aware bond-change agreement on complete maps | 635 / 944 (67.27%) | 976 / 1,014 (96.25%) |
| Reference-core equivalence across all inputs | — | 1,785 / 1,851 (96.43%) |
| Individual reference bond correspondences matched on complete maps | — | 23,750 / 23,996 (98.97%) |
| Symmetry-aware whole-map agreement on complete maps | 635 / 944 (67.27%) | 975 / 1,014 (96.15%) |
| Symmetry-aware bond-change agreement on balanced inputs | 635 / 1,015 (62.56%) | 976 / 1,015 (96.16%) |
| Symmetry-aware bond-change agreement on unbalanced inputs | 481 / 836 (57.54%) | 702 / 836 (83.97%) |
| Symmetry-aware bond-change agreement across all inputs (including partial maps) | 1,116 / 1,851 (60.29%) | 1,678 / 1,851 (90.65%) |
| Symmetry-aware whole-map agreement across all inputs | 1,113 / 1,851 (60.13%) | — |
| Exact whole-map agreement at original positions | 435 / 1,851 (23.50%) | — |
| Exact bond-change agreement at original positions | 982 / 1,851 (53.05%) | — |
| Reference atom pairs matched at original positions | 31,240 / 41,320 (75.61%) | — |
| Symmetry-aware atom-pair recall on returned maps | — | 41,025 / 41,305 (99.32%) |

[Full results and reproduction commands](docs/LIN.md) · [Balanced and unbalanced results](docs/LIN.md#results-by-heavy-atom-balance)

<a name="rdt-pro"></a>

\* Try one of your own reactions in the proprietary edition. [Open RDT Pro][rdt-pro]

[rdt-pro]: https://tools.bioinceptionlabs.com/map

Other studies report results on Lin’s reactions for RXNMapper-v2, LocalMapper, GraphormerMapper and MAPPA. [RXNMapper-v2](https://doi.org/10.1039/d6dd00425c) · [LocalMapper and GraphormerMapper](https://doi.org/10.1038/s41467-024-46364-y) · [MAPPA, Table 4](https://arxiv.org/html/2611.25052v1#S5.T4)

## Documentation

[Mapping algorithm](docs/ALGORITHM.md) · [Example files](docs/examples) · [Change history](docs/CHANGELOG.txt)

## Licence and citations

RDT is released under the GNU Lesser General Public License v3.0. Copyright belongs to Syed Asad Rahman and BioInception. [Licence](LICENSE)

- For RDT, cite Rahman et al., *Reaction Decoder Tool (RDT): Extracting Features from Chemical Reactions*, Bioinformatics (2016). [DOI](https://doi.org/10.1093/bioinformatics/btw096)
- For EC-BLAST, cite Rahman et al., *EC-BLAST: a tool to automatically search and compare enzyme reactions*, Nature Methods (2014). [DOI](https://doi.org/10.1038/nmeth.2803)
- For the SMSD Pro mapping engine, cite Rahman, *SMSD Pro: Coverage-Driven, Tautomer-Aware Maximum Common Substructure Search*, ChemRxiv (2025). [DOI](https://doi.org/10.26434/chemrxiv.15001534)
- For the original SMSD toolkit, cite Rahman et al., *Small Molecule Subgraph Detector (SMSD) toolkit*, Journal of Cheminformatics (2009). [DOI](https://doi.org/10.1186/1758-2946-1-1)
- For the golden dataset, cite Lin et al., Molecular Informatics (2022). [DOI](https://doi.org/10.1002/minf.202100138)

Related work on R-matrix canonicalisation and R-strings is described in M. Leber's dissertation, *Kodierung enzymatischer Reaktionen*, University of Cologne (2008).

Contact [info@bioinceptionlabs.com](mailto:info@bioinceptionlabs.com).
