/*
 * Copyright (c) 2026. BioInception Labs Pvt. Ltd.
 */
package com.bioinceptionlabs.reactionblast.mapping;

import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import org.junit.Test;
import org.openscience.cdk.interfaces.IAtom;
import org.openscience.cdk.silent.SilentChemObjectBuilder;
import org.openscience.cdk.smiles.SmilesParser;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertSame;

public class MappedPartnerRefinementTest {

    private final SmilesParser parser = new SmilesParser(SilentChemObjectBuilder.getInstance());

    @Test
    public void restoresConservedNeighboursAndKeepsMappedMembership() throws Exception {
        var reaction = parser.parseReactionSmiles("CCO>>CC=O");
        var reactant = reaction.getReactants().getAtomContainer(0);
        var product = reaction.getProducts().getAtomContainer(0);
        Map<IAtom, IAtom> mappings = new LinkedHashMap<>();
        mappings.put(reactant.getAtom(0), product.getAtom(1));
        mappings.put(reactant.getAtom(1), product.getAtom(0));
        mappings.put(reactant.getAtom(2), product.getAtom(2));
        List<IAtom> orderedKeys = List.copyOf(mappings.keySet());
        Set<IAtom> partners = Set.copyOf(mappings.values());

        MappedPartnerRefinement.improve(reaction, mappings);

        assertEquals(orderedKeys, List.copyOf(mappings.keySet()));
        assertEquals(partners, Set.copyOf(mappings.values()));
        assertSame(product.getAtom(0), mappings.get(reactant.getAtom(0)));
        assertSame(product.getAtom(1), mappings.get(reactant.getAtom(1)));
        assertSame(product.getAtom(2), mappings.get(reactant.getAtom(2)));
    }

    @Test
    public void keepsPartnersInAReactionWithStereochemistry() throws Exception {
        var reaction = parser.parseReactionSmiles("CCO.F/C=C/F>>CC=O.F/C=C/F");
        var reactant = reaction.getReactants().getAtomContainer(0);
        var product = reaction.getProducts().getAtomContainer(0);
        Map<IAtom, IAtom> mappings = new LinkedHashMap<>();
        mappings.put(reactant.getAtom(0), product.getAtom(1));
        mappings.put(reactant.getAtom(1), product.getAtom(0));
        mappings.put(reactant.getAtom(2), product.getAtom(2));
        Map<IAtom, IAtom> original = Map.copyOf(mappings);

        MappedPartnerRefinement.improve(reaction, mappings);

        assertEquals(original, mappings);
    }

    @Test
    public void reducesOrderEditsWhenConnectivitySitesAreUnchanged() throws Exception {
        var reaction = parser.parseReactionSmiles("CC=C>>CC=C");
        var reactant = reaction.getReactants().getAtomContainer(0);
        var product = reaction.getProducts().getAtomContainer(0);
        Map<IAtom, IAtom> mappings = new LinkedHashMap<>();
        mappings.put(reactant.getAtom(0), product.getAtom(2));
        mappings.put(reactant.getAtom(1), product.getAtom(1));
        mappings.put(reactant.getAtom(2), product.getAtom(0));
        MappedPartnerRefinement.improve(reaction, mappings);

        assertSame(product.getAtom(0), mappings.get(reactant.getAtom(0)));
        assertSame(product.getAtom(2), mappings.get(reactant.getAtom(2)));
    }

    @Test
    public void preservesFormationSitesWhenConnectivityCountIsUnchanged() throws Exception {
        var reaction = parser.parseReactionSmiles("CC(=C)O>>C1C(=C)O1");
        var reactant = reaction.getReactants().getAtomContainer(0);
        var product = reaction.getProducts().getAtomContainer(0);
        Map<IAtom, IAtom> mappings = new LinkedHashMap<>();
        mappings.put(reactant.getAtom(0), product.getAtom(2));
        mappings.put(reactant.getAtom(1), product.getAtom(1));
        mappings.put(reactant.getAtom(2), product.getAtom(0));
        mappings.put(reactant.getAtom(3), product.getAtom(3));
        Map<IAtom, IAtom> original = Map.copyOf(mappings);

        MappedPartnerRefinement.improve(reaction, mappings);

        assertEquals(original, mappings);
    }

    @Test
    public void preservesPartnersWithDifferentIsotopes() throws Exception {
        var reaction = parser.parseReactionSmiles("C[13CH2]O>>[13CH3]C=O");
        var reactant = reaction.getReactants().getAtomContainer(0);
        var product = reaction.getProducts().getAtomContainer(0);
        Map<IAtom, IAtom> mappings = new LinkedHashMap<>();
        mappings.put(reactant.getAtom(0), product.getAtom(1));
        mappings.put(reactant.getAtom(1), product.getAtom(0));
        mappings.put(reactant.getAtom(2), product.getAtom(2));
        Map<IAtom, IAtom> original = Map.copyOf(mappings);

        MappedPartnerRefinement.improve(reaction, mappings);

        assertEquals(original, mappings);
    }
}
