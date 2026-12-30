/*
 * Copyright (c) 2018-2026. BioInception Labs Pvt. Ltd.
 */
package com.bioinceptionlabs.reactionblast.api;

import com.bioinceptionlabs.reactionblast.tools.StandardizeReaction;
import java.util.ArrayList;
import java.util.Comparator;
import java.util.HashMap;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;
import org.junit.Test;
import org.openscience.cdk.aromaticity.Aromaticity;
import org.openscience.cdk.interfaces.IAtom;
import org.openscience.cdk.interfaces.IAtomContainerSet;
import org.openscience.cdk.interfaces.IMapping;
import org.openscience.cdk.interfaces.IReaction;
import org.openscience.cdk.silent.SilentChemObjectBuilder;
import org.openscience.cdk.smiles.SmilesParser;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertFalse;
import static org.junit.Assert.assertNotNull;
import static org.junit.Assert.assertNull;
import static org.junit.Assert.assertTrue;

public class RDTSmilesTest {

    @Test
    public void retainsExplicitAromaticBondsInBenzene() throws Exception {
        checkIdentity("[CH]1:[CH]:[CH]:[CH]:[CH]:[CH]:1", 6);
    }

    @Test
    public void retainsExplicitAromaticBondsInPyridine() throws Exception {
        checkIdentity("[N]1:[CH]:[CH]:[CH]:[CH]:[CH]:1", 6);
    }

    @Test
    public void acceptsBothAromaticNotationsInOneReaction() throws Exception {
        checkIdentity("c1ccoc1.[CH]1:[CH]:[CH]:[CH]:[CH]:[CH]:1", 11);
    }

    private static final String BENZENE = "[CH]1:[CH]:[CH]:[CH]:[CH]:[CH]:1";

    @Test
    public void atomMapsAreNotAromaticBonds() throws Exception {
        String ring = "[cH:1]1[cH:2][cH:3][cH:4][cH:5][cH:6]1";
        var parser = new SmilesParser(SilentChemObjectBuilder.getInstance());
        String smiles = ring + ">>" + ring;
        assertFalse(AromaticMapping.assignOrders(parser.parseReactionSmiles(smiles), smiles));
        checkIdentity(ring, 6);
    }

    @Test
    public void avoidsOpeningAnUnchangedRing() throws Exception {
        String smiles = BENZENE + ">>" + BENZENE;
        IReaction broken = pairing(smiles, 1, 0, 2, 3, 4, 5);
        IReaction intact = pairing(smiles, 0, 1, 2, 3, 4, 5);
        var changes = AromaticMapping.compare(broken, intact, smiles, false);
        assertNotNull(changes);
        IReaction mapped = changes.getReaction();
        assertEquals(6, mapped.getMappingCount());
        assertEquals(edges(mapped.getReactants()), edges(mapped.getProducts()));
        assertTrue(changes.getFormedCleavedWFingerprint().getFeatures().isEmpty());
        assertNull(AromaticMapping.compare(intact, broken, smiles, false));
        assertTrue(AromaticMapping.preservesMaximumBonds(intact));
        assertFalse(AromaticMapping.preservesMaximumBonds(broken));
    }

    @Test
    public void doesNotExchangeUnrelatedAtomsOnATie() throws Exception {
        String side = BENZENE + ".CC";
        String smiles = side + ">>" + side;
        IReaction intact = pairing(smiles, 0, 1, 2, 3, 4, 5, 6, 7);
        IReaction rotated = pairing(smiles, 1, 2, 3, 4, 5, 0, 7, 6);
        assertNull(AromaticMapping.compare(intact, rotated, smiles, false));
        IReaction mixed = pairing(smiles, 6, 1, 2, 3, 4, 5, 0, 7);
        IReaction reassigned = pairing(smiles, 6, 2, 3, 4, 5, 0, 1, 7);
        assertNull(AromaticMapping.compare(mixed, reassigned, smiles, false));
    }

    @Test
    public void keepsRingAndChainAtomsDistinctOnATie() throws Exception {
        String side = BENZENE + ".CC1CC1";
        String smiles = side + ">>" + side;
        IReaction first = pairing(smiles, 0, 1, 2, 3, 6, 7, 4, 5, 8, 9);
        IReaction reflected = pairing(smiles, 3, 2, 1, 0, 6, 7, 5, 4, 8, 9);
        assertNull(AromaticMapping.compare(first, reflected, smiles, false));
    }

    @Test
    public void permitsRingReflectionAwayFromAnUnchangedAlkene() throws Exception {
        String side = "F/C=C/[C]1:[CH]:[CH]:[CH]:[CH]:[CH]:1";
        String smiles = side + ">>" + side;
        IReaction first = pairing(smiles, 0, 1, 2, 3, 4, 5, 6, 7, 8);
        IReaction reflected = pairing(smiles, 0, 1, 2, 3, 8, 7, 6, 5, 4);
        var result = AromaticMapping.compare(first, reflected, smiles, false);
        assertNotNull(result);
        assertTrue(result.getStereoChangesWFingerprint().getFeatures().isEmpty());
        assertEquals(edges(result.getReaction().getReactants()), edges(result.getReaction().getProducts()));
    }

    @Test
    public void distinguishesRingReflectionsFromExchangingRings() throws Exception {
        String side = "[C]1(:[CH]:[CH]:[CH]:[CH]:[CH]:1)-[C]2:[CH]:[CH]:[CH]:[CH]:[CH]:2";
        String smiles = side + ">>" + side;
        IReaction first = pairing(smiles, 0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11);
        IReaction reflected = pairing(smiles, 0, 5, 4, 3, 2, 1, 6, 11, 10, 9, 8, 7);
        IReaction exchanged = pairing(smiles, 6, 7, 8, 9, 10, 11, 0, 1, 2, 3, 4, 5);
        assertNotNull(AromaticMapping.compare(first, reflected, smiles, false));
        assertNull(AromaticMapping.compare(first, exchanged, smiles, false));
    }

    @Test
    public void recognisesAnUnavoidableJoinButRejectsExtraBreaks() throws Exception {
        String smiles = "CCC.CC>>CCCC";
        assertTrue(AromaticMapping.preservesMaximumBonds(pairing(smiles, 0, 1, 2, 3)));
        assertFalse(AromaticMapping.preservesMaximumBonds(pairing(smiles, 0, 2, 1, 3)));
        assertFalse(AromaticMapping.preservesMaximumBonds(pairing(smiles, 0, 1, 2)));
        assertFalse(AromaticMapping.preservesMaximumBonds(pairing("CC>>C=C", 0, 1)));
    }

    @Test
    public void doesNotExchangeOneBrokenRingForAnotherOnATie() throws Exception {
        String smiles = BENZENE + ">>" + BENZENE;
        IReaction first = pairing(smiles, 1, 0, 2, 3, 4, 5);
        IReaction second = pairing(smiles, 2, 1, 0, 3, 4, 5);
        assertNull(AromaticMapping.compare(first, second, smiles, false));
    }

    @Test
    public void protectsTheStereoCarrierOnATie() throws Exception {
        String side = "F/C=C/[C]1:[CH]:[CH]:[CH]:[CH]:[CH]:1";
        String smiles = side + ">>" + side;
        IReaction first = pairing(smiles, 0, 1, 2, 4, 5, 6, 7, 8, 3);
        IReaction second = pairing(smiles, 0, 1, 2, 5, 6, 7, 8, 3, 4);
        assertNull(AromaticMapping.compare(first, second, smiles, false));
    }

    @Test
    public void leavesUnpairedAtomsWithDistinctLabels() throws Exception {
        String smiles = BENZENE + ">>" + BENZENE;
        IReaction first = pairing(smiles, 1, 0, 2, 3, 4);
        IReaction second = pairing(smiles, 0, 1, 2, 3, 4);
        var result = AromaticMapping.compare(first, second, smiles, false);
        assertNotNull(result);
        IReaction mapped = result.getReaction();
        assertEquals(5, mapped.getMappingCount());
        var shared = new HashSet<>(mappedElements(mapped.getReactants()).keySet());
        shared.retainAll(mappedElements(mapped.getProducts()).keySet());
        assertEquals(5, shared.size());
    }

    private static IReaction pairing(String smiles, int... productIndices) throws Exception {
        var parser = new SmilesParser(SilentChemObjectBuilder.getInstance());
        IReaction input = parser.parseReactionSmiles(smiles);
        input.setID("ring");
        AromaticMapping.assignOrders(input, smiles);
        IReaction reaction = new StandardizeReaction().standardize(input);
        var left = atoms(reaction.getReactants());
        var right = atoms(reaction.getProducts());
        for (int i = 0; i < productIndices.length; i++) {
            reaction.addMapping(reaction.getBuilder().newInstance(IMapping.class,
                    left.get(i), right.get(productIndices[i])));
        }
        return reaction;
    }

    private static List<IAtom> atoms(IAtomContainerSet side) {
        var list = new ArrayList<IAtom>();
        for (var mol : side.atomContainers()) {
            for (var atom : mol.atoms()) list.add(atom);
        }
        list.sort(Comparator.comparing((IAtom atom) -> {
                    String id = atom.getProperty(StandardizeReaction.SOURCE_ATOM_ID);
                    return id.substring(0, id.lastIndexOf(':'));
                })
                .thenComparingInt(atom -> {
                    String id = atom.getProperty(StandardizeReaction.SOURCE_ATOM_ID);
                    return Integer.parseInt(id.substring(id.lastIndexOf(':') + 1));
                }));
        return list;
    }

    private static Set<String> edges(IAtomContainerSet side) {
        Set<String> result = new HashSet<>();
        for (var mol : side.atomContainers()) {
            for (var bond : mol.bonds()) {
                int from = bond.getBegin().getMapIdx();
                int to = bond.getEnd().getMapIdx();
                result.add(Math.min(from, to) + "-" + Math.max(from, to));
            }
        }
        return result;
    }

    private static void checkIdentity(String input, int atomCount) throws Exception {
        ReactionResult result = RDT.map(input + ">>" + input);
        assertTrue(result.isMapped());
        var parser = new SmilesParser(SilentChemObjectBuilder.getInstance());
        var reaction = parser.parseReactionSmiles(result.getMappedSmiles());
        var reactants = mappedElements(reaction.getReactants());
        assertEquals(atomCount, reactants.size());
        assertEquals(reactants, mappedElements(reaction.getProducts()));
        assertEquals(edges(reaction.getReactants()), edges(reaction.getProducts()));
        assertEquals(0, result.getTotalBondChanges());
    }

    private static Map<Integer, String> mappedElements(IAtomContainerSet side) {
        Map<Integer, String> elements = new HashMap<>();
        for (var ring : side.atomContainers()) {
            assertEquals(ring.getAtomCount(), ring.getBondCount());
            Aromaticity.apply(Aromaticity.Model.Daylight, ring);
            for (var bond : ring.bonds()) {
                assertTrue("Expected an aromatic ring after reading the mapped SMILES", bond.isAromatic());
            }
            for (var atom : ring.atoms()) {
                assertTrue(atom.getMapIdx() > 0);
                assertNull(elements.put(atom.getMapIdx(), atom.getSymbol()));
            }
        }
        return elements;
    }
}
