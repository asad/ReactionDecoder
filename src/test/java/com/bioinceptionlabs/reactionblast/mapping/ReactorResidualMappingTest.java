/*
 * Copyright (c) 2026. BioInception Labs Pvt. Ltd.
 */
package com.bioinceptionlabs.reactionblast.mapping;

import org.junit.Test;
import org.openscience.cdk.interfaces.IAtom;
import org.openscience.cdk.interfaces.IAtomContainer;
import org.openscience.cdk.interfaces.IMapping;
import org.openscience.cdk.interfaces.IReaction;
import org.openscience.cdk.silent.SilentChemObjectBuilder;
import org.openscience.cdk.smiles.SmilesParser;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertFalse;
import static org.junit.Assert.assertTrue;
import static org.openscience.cdk.CDKConstants.MAPPED;

public class ReactorResidualMappingTest {

    @Test
    public void labelsOnlyPairsWithBothAtomsPresent() throws Exception {
        SmilesParser parser = new SmilesParser(SilentChemObjectBuilder.getInstance());
        IReaction reference = parser.parseReactionSmiles("CCO>>CCO");
        IAtomContainer reactants = reference.getReactants().getAtomContainer(0);
        IAtomContainer products = reference.getProducts().getAtomContainer(0);
        for (int index = 0; index < 3; index++) {
            reactants.getAtom(index).setID(Integer.toString(index + 1));
            products.getAtom(index).setID(Integer.toString(index + 1));
        }

        IReaction coreMapping = (IReaction) reference.clone();
        IAtomContainer coreReactants = coreMapping.getReactants().getAtomContainer(0);
        IAtomContainer coreProducts = coreMapping.getProducts().getAtomContainer(0);
        coreProducts.getAtom(0).setID("4");
        coreReactants.getAtom(1).setID("4");
        for (int index = 0; index < 3; index++) {
            coreMapping.addMapping(coreMapping.getBuilder().newInstance(IMapping.class,
                    coreReactants.getAtom(index), coreProducts.getAtom(index)));
        }

        IReaction mappedReaction = (IReaction) reference.clone();
        Reactor.MappingHandler.cleanMapping(mappedReaction);
        int nextLabel = Reactor.MappingHandler.setMappingFlags(mappedReaction, reference, coreMapping, 1);

        IAtomContainer mappedReactants = mappedReaction.getReactants().getAtomContainer(0);
        IAtomContainer mappedProducts = mappedReaction.getProducts().getAtomContainer(0);
        for (int index = 0; index < 2; index++) {
            assertUnmapped(mappedReactants.getAtom(index));
            assertUnmapped(mappedProducts.getAtom(index));
        }
        assertMappedPair(mappedReactants.getAtom(2), mappedProducts.getAtom(2), "1");
        assertEquals(2, nextLabel);
    }

    @Test
    public void completesUniqueResidualPairs() throws Exception {
        IReaction reaction = withMappedEthylGroup("CC.[C-]#[O+]>>CCC=O");
        IAtomContainer carbonMonoxide = reaction.getReactants().getAtomContainer(1);
        IAtomContainer product = reaction.getProducts().getAtomContainer(0);

        assertEquals(5, Reactor.completeUnambiguousHeavyAtomPairs(reaction, 3));

        assertEquals("1", product.getAtom(0).getID());
        assertEquals("2", product.getAtom(1).getID());
        assertMappedPair(carbonMonoxide.getAtom(0), product.getAtom(2), "3");
        assertMappedPair(carbonMonoxide.getAtom(1), product.getAtom(3), "4");
    }

    @Test
    public void leavesAllResidualAtomsUnmappedIfAnyPairIsAmbiguous() throws Exception {
        IReaction reaction = withMappedEthylGroup("CC.[C-]#[O+].C>>CCCC=O");
        IAtom residualOxygen = reaction.getReactants().getAtomContainer(1).getAtom(1);
        IAtom productOxygen = reaction.getProducts().getAtomContainer(0).getAtom(4);

        assertEquals(3, Reactor.completeUnambiguousHeavyAtomPairs(reaction, 3));
        assertUnmapped(residualOxygen);
        assertUnmapped(productOxygen);
    }

    @Test
    public void leavesResidualAtomsUnmappedIfIsotopesDiffer() throws Exception {
        IReaction reaction = withMappedEthylGroup("CC.[13C-]#[O+]>>CCC=O");
        IAtomContainer carbonMonoxide = reaction.getReactants().getAtomContainer(1);
        IAtomContainer product = reaction.getProducts().getAtomContainer(0);

        assertEquals(3, Reactor.completeUnambiguousHeavyAtomPairs(reaction, 3));
        assertUnmapped(carbonMonoxide.getAtom(0));
        assertUnmapped(carbonMonoxide.getAtom(1));
        assertUnmapped(product.getAtom(2));
        assertUnmapped(product.getAtom(3));
    }

    @Test
    public void leavesResidualAtomsUnmappedIfAnExistingPairHasDifferentIsotopes() throws Exception {
        IReaction reaction = withMappedEthylGroup("[13CH3]C.[C-]#[O+]>>CCC=O");

        assertEquals(3, Reactor.completeUnambiguousHeavyAtomPairs(reaction, 3));
        assertUnmapped(reaction.getReactants().getAtomContainer(1).getAtom(0));
        assertUnmapped(reaction.getProducts().getAtomContainer(0).getAtom(2));
    }

    private static IReaction withMappedEthylGroup(String smiles) throws Exception {
        SmilesParser parser = new SmilesParser(SilentChemObjectBuilder.getInstance());
        IReaction reaction = parser.parseReactionSmiles(smiles);
        Reactor.MappingHandler.cleanMapping(reaction);
        IAtomContainer reactant = reaction.getReactants().getAtomContainer(0);
        IAtomContainer product = reaction.getProducts().getAtomContainer(0);
        for (int index = 0; index < 2; index++) {
            String label = Integer.toString(index + 1);
            reactant.getAtom(index).setID(label);
            product.getAtom(index).setID(label);
            reactant.getAtom(index).setFlag(MAPPED, true);
            product.getAtom(index).setFlag(MAPPED, true);
        }
        return reaction;
    }

    private static void assertMappedPair(IAtom reactant, IAtom product, String label) {
        assertEquals(label, reactant.getID());
        assertEquals(label, product.getID());
        assertTrue(reactant.getFlag(MAPPED));
        assertTrue(product.getFlag(MAPPED));
    }

    private static void assertUnmapped(IAtom atom) {
        assertEquals("-1", atom.getID());
        assertFalse(atom.getFlag(MAPPED));
    }
}
