<p align="center">
  <img src="docs/images/rdt-logo.svg" alt="Reaction Decoder Tool logo" width="360">
</p>

# Reaction Decoder Tool (RDT) v4.2.2

RDT is an open-source tool for mapping reactant atoms to product atoms, identifying bond and stereochemistry changes, and comparing reaction fingerprints.

For supported molecule pairs in balanced reactions, RDT uses CDK for maximum common substructure searches, with SMSD as a fallback. [Mapping algorithm](docs/ALGORITHM.md)

## Quick start

Run RDT with JDK 25. [Download the latest published release](https://github.com/asad/ReactionDecoder/releases/latest)

To build from source, use Maven from the repository root.

```sh
mvn -P local package
java -jar target/rdt-4.2.2-jar-with-dependencies.jar --help
```

Build coordinates are `com.bioinceptionlabs:rdt:4.2.2`. This version uses CDK 2.14.1 and SMSD 8.2.1. [Build configuration](pom.xml)

## Command line

Run these examples from the repository root. RDT writes reports to the working directory.

### Map a reaction from SMILES

```sh
java -Djava.awt.headless=true -jar target/rdt-4.2.2-jar-with-dependencies.jar \
  -j AAM -Q SMI -q 'CC(=O)O.OCC>>CC(=O)OCC.O' -f TEXT -g
```

### Draw bond changes from an existing atom map

The example draws the acetylation of salicylic acid. Conserved fragments keep their colour. Peach marks bond cleavage, green marks bond formation, and atom labels use element colours.

```sh
reactants='[CH3:1][C:2](=[O:3])[O:4][C:5](=[O:6])[CH3:7].[OH:8][c:9]1[cH:10][cH:11][cH:12][cH:13][c:14]1[C:15](=[O:16])[OH:17]'
products='[CH3:7][C:5](=[O:6])[O:8][c:9]1[cH:10][cH:11][cH:12][cH:13][c:14]1[C:15](=[O:16])[OH:17].[CH3:1][C:2](=[O:3])[OH:4]'
java -Djava.awt.headless=true -jar target/rdt-4.2.2-jar-with-dependencies.jar \
  -j ANNOTATE -Q SMI -q "$reactants>>$products" -u -f XML -g
```

![Acetylation of salicylic acid with shared fragment tints and coloured bond changes](docs/images/reaction-depiction.png)

`-u` keeps an eligible supplied atom map. `-g` writes the depicted reaction to `ECBLAST_smiles_ANNONATE.png` next to the report.

### Compare two reactions

```sh
java -Djava.awt.headless=true -jar target/rdt-4.2.2-jar-with-dependencies.jar \
  -j COMPARE -Q SMI -q 'CC(=O)O.CO>>CC(=O)OC.O' \
  -T SMI -t 'CCO>>CC=O' -f BOTH
```

The report gives weighted similarities for bond changes (BC), reaction centres (RC) and reaction structure (ST). To compare RXN files, set `-Q RXN` and `-T RXN` and pass the two file paths with `-q` and `-t`. Add `-u` to keep eligible supplied maps or `-g` to draw both reactions.

## Java API

Use `RDT.map` to map reaction SMILES and extract EC-BLAST-style fingerprints. This example reuses a mapped result to compare two reactions.

```java
import com.bioinceptionlabs.reactionblast.api.RDT;
import com.bioinceptionlabs.reactionblast.api.ReactionResult;

public class Example {
    public static void main(String[] args) {
        ReactionResult result = RDT.map("CC(=O)O.CO>>CC(=O)OC.O");
        ReactionResult other = RDT.map("CCO>>CC=O");

        System.out.println(result.getMappedSmiles());
        System.out.println(result.getTotalBondChanges());
        System.out.println(result.getFormedCleavedBonds());
        System.out.println(result.getOrderChangedBonds());
        System.out.println(result.similarity(other));
    }
}
```

Save this as `Example.java` and run it from the repository root.

```sh
java -cp target/rdt-4.2.2-jar-with-dependencies.jar Example.java
```

Java similarity is set Tanimoto across the combined change and reaction-centre features. Use `RDT.compare` to map and compare two reaction SMILES directly, or keep the `ReactionResult` objects to rank a collection by similarity.

Use `ReactionMechanismTool` to control mapping options or inspect the selected solution. It accepts CDK's `IReaction` and RDT's `ReactionGraph` interface. [Mapping API](src/main/java/com/bioinceptionlabs/reactionblast/mechanism/ReactionMechanismTool.java) · [Reaction graph](src/main/java/com/bioinceptionlabs/reactionblast/model/ReactionGraph.java) · [CDK adapter](src/main/java/com/bioinceptionlabs/reactionblast/cdk/CDKAdapter.java)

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

The open-source figures below are from RDT v4.2.1. The 1,851 reactions include 1,015 balanced inputs with equal heavy-atom counts by element and 836 unbalanced inputs. A complete map pairs every heavy atom and wildcard on both sides.

| Mapping coverage | Open-source RDT v4.2.1 | Proprietary RDT Pro [\*](#rdt-pro) |
| --- | ---: | ---: |
| Access | [Local JAR and Java API](#quick-start) | [Argo Map][argo] |
| Complete maps on balanced inputs | 990 / 1,015 (97.54%) | 1,015 / 1,015 (100.00%) |
| Valid partial maps on balanced inputs | 25 / 1,015 (2.46%) | 0 / 1,015 (0.00%) |
| Valid partial maps on unbalanced inputs | 836 / 836 (100.00%) | 836 / 836 (100.00%) |
| Total valid maps (complete or partial) | 1,851 / 1,851 (100.00%) | 1,851 / 1,851 (100.00%) |

#### Agreement with the reference

The editions use separate scorers. Open-source RDT excludes bonds with an unmapped endpoint. RDT Pro scores exact bond-change agreement on the mapped core. An em dash marks an unreported result.

| Agreement measure | Open-source RDT v4.2.1 | Proprietary RDT Pro |
| --- | ---: | ---: |
| Whole-map agreement on complete maps | 738 / 990 (74.55%) | 981 / 1,015 (96.65%) |
| Bond-change agreement on complete maps | 738 / 990 (74.55%) | 982 / 1,015 (96.75%) |
| Whole-map agreement across all inputs | 1,225 / 1,851 (66.18%) | — |
| Bond-change agreement across all inputs | 1,228 / 1,851 (66.34%) | 1,694 / 1,851 (91.52%) |
| Reference-core equivalence across all inputs | — | 1,794 / 1,851 (96.92%) |
| Individual reference bond correspondences matched on complete maps | — | 23,786 / 24,012 (99.06%) |

[Results by balance, exact scores and reproduction commands](docs/LIN.md#rdt-v421)

<a name="rdt-pro"></a>

\* The RDT Pro figures are from the 31 December 2026 single-map evaluation. [RDT Pro benchmark details](docs/LIN.md#rdt-pro) · [Try RDT Pro in Argo Map][argo]

[argo]: https://tools.bioinceptionlabs.com/map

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
