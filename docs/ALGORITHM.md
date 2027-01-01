# Reaction Decoder Tool mapping algorithm

Syed Asad Rahman, BioInception PVT LTD. [info@bioinceptionlabs.com](mailto:info@bioinceptionlabs.com)

Reaction Decoder Tool (RDT) uses graph matching to assign atoms in reactants
to atoms in products. It looks for conserved structure, ranks candidate maps
by coverage and chemical changes, and reports the changes implied by the
selected map.

RDT uses CDK for reaction input and output, atom typing, aromaticity,
ring perception and depiction. Both CDK and SMSD supply maximum common
substructure (MCS) searches. SMSD also supplies the substructure searches.
[Build configuration](../pom.xml)

## Input and standardisation

The command line accepts reaction SMILES and MDL RXN V2000. The Java API accepts
reaction SMILES through `RDT.map` and CDK `IReaction` or RDT `ReactionGraph`
through `ReactionMechanismTool`. Pass `-u` to retain an eligible supplied atom
map when mapping, annotating or comparing on the command line. [Usage](../README.md)

For fresh mapping, RDT prepares working copies and assigns identifiers that
trace atoms to their original component and position. Separate occurrences of
the same molecule can therefore contribute separate atom pairs. The reaction
standardiser can move likely spectators to the agent side using a list of
common reagents, a catalyst-metal check, and fingerprint similarity to
products. Element counts guard the common-reagent and similarity checks.
[Standardisation](../src/main/java/com/bioinceptionlabs/reactionblast/tools/StandardizeReaction.java)

## Mapping strategies

A map pairs each mapped reactant atom with one product atom of the same
element. Atoms can remain unmapped, for example when the input omits a product
or a source of atoms. RDT searches for candidate maps with four strategies.

| Strategy | Selection bias |
| --- | --- |
| MIN | Favours smaller overlaps among eligible containment pairs in early rounds. |
| MAX | Favours larger overlaps among eligible containment pairs in early rounds and matches bond orders in the MCS fallback. |
| MIXTURE | Uses chemistry-specific pairing rules during initial assignment. |
| RINGS | Applies ring-aware matching constraints. |

If both sides contain the same multiset of stereochemical structures, RDT
uses MIN alone. For other reactions with at most five reactant and product
components after standardisation, it tries MIN first, or RINGS first when
complex mapping is enabled and rings are present. Use `-c` for complex mapping.
If the first map pairs every heavy atom in the working reaction without
residual completion and the result is non-identity, RDT stops for unbalanced
inputs and checks one bond-order-sensitive alternative for balanced inputs.
RDT can complete a partial map on balanced working structures when the
existing pairs are consistent and each unmatched atom has one possible
partner of the same element and isotope. Larger reactions and small reactions
that need residual completion or fail the coverage check try the remaining
applicable strategies in parallel.
[Strategy execution](../src/main/java/com/bioinceptionlabs/reactionblast/mapping/CallableAtomMappingTool.java)

## Matching molecules and assembling a map

On reactions where each component has a distinct bond-preserving partner
across the arrow, RDT can pair those components before the general search.
This handles unchanged structures that appear in a different order. The
component pairing also has a limited fallback for double-bond stereo changes
with conserved connectivity.
[Component pairing](../src/main/java/com/bioinceptionlabs/reactionblast/mapping/algorithm/MappingChecks.java)

For the general search, RDT can use working atom order to map structurally
identical pairs. It screens the remaining pairs by relative size and
path-fingerprint similarity. For eligible connected pairs it tries
substructure containment, with a second pass that relaxes atom typing.
When containment fails, RDT tries CDK MCS for supported pairs from
heavy-atom-balanced reactions. SMSD handles other pairs. If CDK yields no
usable result and time remains, RDT falls back to SMSD. Strict aromatic
matching distinguishes aromatic and aliphatic sites.
[Pair matching](../src/main/java/com/bioinceptionlabs/reactionblast/mapping/GraphMatcher.java)

For each strategy, RDT scores the available pairs by atom overlap,
similarity, stereochemistry, fragmentation, bond energy and mapped carbon
count. Before removing any atoms from the working graphs, it checks that
both endpoints of each pair are still present and that each atom is used
once. RDT refreshes affected pairs and discards cached atom pairs when it
clears their scores. This allows one reactant to contribute atoms to several
products, or several reactants to contribute atoms to one product.
[Pair assignment](../src/main/java/com/bioinceptionlabs/reactionblast/mapping/algorithm/GameTheoryEngine.java)

Before assigning the final atom labels, RDT can exchange compatible
partners within a component to reduce bond edits. An exchange keeps the
same atoms mapped on both sides. It must reduce the number of bond
formations and cleavages or preserve their locations.
[Map refinement](../src/main/java/com/bioinceptionlabs/reactionblast/mapping/MappedPartnerRefinement.java)

## Selecting the result

RDT discards failed strategies and maps with invalid pairs. It favours
complete maps and uses heavy-atom coverage when ranking candidates for
balanced inputs. It removes duplicates using coverage counts and the
original atom positions of the mapped pairs. The quick score estimates
bond and fragment changes and treats alternate Kekulé bond orders as
equivalent when the bond is aromatic and in a ring on both sides.

RDT calculates detailed bond changes for the shortlist and compares its
maps by bond and stereo changes, fragmentation and bond energy. Ties can be
resolved by the atom-position signature.
[Candidate selection](../src/main/java/com/bioinceptionlabs/reactionblast/mechanism/ReactionMechanismTool.java)

## Bond changes and output

The selected map links corresponding atoms so RDT can detect bond
formation, cleavage, bond-order changes and stereochemistry changes such as
E/Z isomerisation. Equivalent aromatic bond representations are considered
when checking order changes.
[Bond-change calculation](../src/main/java/com/bioinceptionlabs/reactionblast/mechanism/BondChangeCalculator.java)

The Java result provides mapped reaction SMILES and weighted fingerprints
for formed and cleaved bonds, changes in bond order, stereo changes and
the reaction centre. It also provides a sorted signature of these patterns
and a SHA-256 hash derived from their graph. The command line can write
mapped RXN, text or XML reports and a CDK reaction image.
[Java result](../src/main/java/com/bioinceptionlabs/reactionblast/api/ReactionResult.java) · [Depiction example](../README.md#draw-bond-changes-from-an-existing-atom-map)

The command-line comparison reports three weighted Tanimoto scores for
bond changes, reaction centres and reaction structure. Java
`ReactionResult.similarity` uses set Tanimoto across the combined change
and reaction-centre features. Keep the mapped results to compare a query
with a collection without remapping every reaction.
[Comparison example](../README.md#compare-two-reactions)

## Benchmark and references

The Lin Golden dataset guide explains how RDT measures exact agreement
and agreement up to symmetry, with separate results for reactions whose
heavy-element counts are balanced and unbalanced. [Lin benchmark](LIN.md)

- Rahman et al. *Reaction Decoder Tool (RDT): extracting features from chemical reactions*. Bioinformatics 32, 2065–2066 (2016). [Paper](https://doi.org/10.1093/bioinformatics/btw096)
- Rahman et al. *EC-BLAST: a tool to automatically search and compare enzyme reactions*. Nature Methods 11, 171–174 (2014). [Paper](https://doi.org/10.1038/nmeth.2803)
- Rahman et al. *Small Molecule Subgraph Detector (SMSD) toolkit*. Journal of Cheminformatics 1, 12 (2009). [Paper](https://doi.org/10.1186/1758-2946-1-12)

Copyright © 2003–2026 Syed Asad Rahman. [GNU LGPL v3.0](../LICENSE)
