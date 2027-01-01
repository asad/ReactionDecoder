<p align="center">
  <img src="docs/images/rdt-logo.svg" alt="Reaction Decoder Tool logo" width="360">
</p>

# Reaction Decoder Tool (RDT) v4.2.2

RDT maps reactant atoms to products, identifies bond and stereochemistry changes, and compares reaction fingerprints.

## Quick start

Use JDK 25. [Download the executable JAR](https://github.com/asad/ReactionDecoder/releases/download/v4.2.2/rdt-4.2.2-jar-with-dependencies.jar) and run these commands from its directory.

```sh
RDT_JAR=rdt-4.2.2-jar-with-dependencies.jar
java -jar "$RDT_JAR" --help
```

To build from source, run this from the repository root.

```sh
mvn -P local package
RDT_JAR=target/rdt-4.2.2-jar-with-dependencies.jar
```

Build coordinates are `com.bioinceptionlabs:rdt:4.2.2`. [Build configuration](pom.xml)

## Command line

Use the JAR path set above. Reports are written to the working directory.

### Map a reaction from SMILES

```sh
java -Djava.awt.headless=true -jar "$RDT_JAR" \
  -j AAM -Q SMI -q 'CC(=O)O.OCC>>CC(=O)OCC.O' -f TEXT -g
```

### Draw bond changes from an existing atom map

![Acetylation of salicylic acid with shared fragment tints and coloured bond changes](docs/images/reaction-depiction.png)

<details>
<summary>Command for this drawing</summary>

```sh
reactants='[CH3:1][C:2](=[O:3])[O:4][C:5](=[O:6])[CH3:7].[OH:8][c:9]1[cH:10][cH:11][cH:12][cH:13][c:14]1[C:15](=[O:16])[OH:17]'
products='[CH3:7][C:5](=[O:6])[O:8][c:9]1[cH:10][cH:11][cH:12][cH:13][c:14]1[C:15](=[O:16])[OH:17].[CH3:1][C:2](=[O:3])[OH:4]'
java -Djava.awt.headless=true -jar "$RDT_JAR" \
  -j ANNOTATE -Q SMI -q "$reactants>>$products" -u -f XML -g
```

`-u` keeps the supplied map when eligible. `-g` writes `ECBLAST_smiles_ANNONATE.png`.

</details>

### Compare two reactions

```sh
java -Djava.awt.headless=true -jar "$RDT_JAR" \
  -j COMPARE -Q SMI -q 'CC(=O)O.CO>>CC(=O)OC.O' \
  -T SMI -t 'CCO>>CC=O' -f BOTH
```

The report gives weighted similarities for bond changes, reaction centres and reaction structure. Use `-Q RXN` and `-T RXN` for RXN files.

## Java API

`RDT.map` maps reaction SMILES and extracts EC-BLAST-style fingerprints. Save this as `Example.java`.

```java
import com.bioinceptionlabs.reactionblast.api.RDT;

public class Example {
    public static void main(String[] args) {
        var result = RDT.map("CC(=O)O.CO>>CC(=O)OC.O");
        System.out.println(result.getMappedSmiles());
        System.out.println(result.getFormedCleavedBonds());
        System.out.println(result.similarity(RDT.map("CCO>>CC=O")));
    }
}
```

```sh
java -cp "$RDT_JAR" Example.java
```

Use `RDT.compare` for a one-off comparison. Keep mapped results to compare against a collection. [Java API](src/main/java/com/bioinceptionlabs/reactionblast/api/RDT.java)

### Migrating from earlier releases

Update `aamtool` and `reactionblast` imports from `uk.ac.ebi` to `com.bioinceptionlabs`. `Substructure.getLastSearchResult()` returns `Substructure.SubstructureResult`.

## Tests and benchmarks

Run `mvn test` for fast tests, `mvn -P full-tests test` for extended tests, or `mvn -P benchmarks test` for benchmarks.

### Lin Golden dataset

Both editions evaluated all 1,851 reactions. Valid maps include complete and partial maps. The agreement figures use different scorers.

| Measure | Open-source RDT v4.2.1 | Proprietary RDT Pro [\*](#rdt-pro) |
| --- | ---: | ---: |
| Valid maps | 1,851 / 1,851 (100%) | 1,851 / 1,851 (100%) |
| Complete maps on balanced inputs | 990 / 1,015 (97.54%) | 1,015 / 1,015 (100%) |
| Whole-map agreement on complete maps | 738 / 990 (74.55%) | 981 / 1,015 (96.65%) |
| Bond-change agreement across all inputs | 1,228 / 1,851 (66.34%) | 1,694 / 1,851 (91.52%) |

[Full results, scoring and reproduction commands](docs/LIN.md)

<a name="rdt-pro"></a>

\* RDT Pro figures are from the 31 December 2026 single-map evaluation. [Try RDT Pro in Argo Map](https://tools.bioinceptionlabs.com/map)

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
