/*
 * Copyright (c) 2026. BioInception Labs Pvt. Ltd.
 */
package com.bioinceptionlabs.reactionblast.mapping;

import com.bioinception.smsd.core.MCS;
import org.junit.Test;
import org.openscience.cdk.interfaces.IAtomContainer;
import org.openscience.cdk.silent.SilentChemObjectBuilder;
import org.openscience.cdk.smiles.SmilesParser;
import org.openscience.smsd.AtomBondMatcher;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertFalse;
import static org.junit.Assert.assertTrue;

public class CDKMCSMappingTest {

    private final SmilesParser parser = new SmilesParser(SilentChemObjectBuilder.getInstance());

    @Test
    public void retainsTiedCandidatesForChemicalScoring() throws Exception {
        IAtomContainer query = parser.parseSmiles("CCO");
        IAtomContainer target = parser.parseSmiles("COC");

        assertTrue(CDKMCSMapping.supports(query, target, options()));
        CDKMCSMapping result = search(query, target);

        assertTrue(result.isSearchComplete());
        assertTrue(result.getMappingCount() > 1);
        SmsdReactionMappingEngine.getInstance().applyDefaultFilters(result);
        assertEquals(2, result.getFirstAtomMapping().getCount());
    }

    @Test
    public void preservesIsotopeIdentity() throws Exception {
        IAtomContainer query = parser.parseSmiles("[13CH3]CO");
        IAtomContainer target = parser.parseSmiles("COC");

        CDKMCSMapping result = search(query, target);

        assertTrue(result.isSearchComplete());
        assertEquals(2, result.getFirstAtomMapping().getCount());
        assertFalse(result.getFirstAtomMapping().getMappingsByAtoms().containsKey(query.getAtom(0)));
    }

    @Test
    public void strictAromaticityDistinguishesAliphaticAndAromaticRings() throws Exception {
        IAtomContainer query = parser.parseSmiles("C1CCCCC1");
        IAtomContainer target = parser.parseSmiles("c1ccccc1");
        MCS.Options options = options();
        CDKMCSMapping strict = new CDKMCSMapping(query, target, AtomBondMatcher.atomMatcher(false, false),
                AtomBondMatcher.bondMatcher(false, true), options, options.timeoutMillis);

        assertTrue(strict.isSearchComplete());
        assertEquals(0, strict.getMappingCount());
        assertEquals(6, search(query, target).getFirstAtomMapping().getCount());
    }

    @Test
    public void leavesPseudoAtomsToTheFallback() throws Exception {
        IAtomContainer query = parser.parseSmiles("C*");
        IAtomContainer target = parser.parseSmiles("CO");

        assertFalse(CDKMCSMapping.supports(query, target, options()));
    }

    @Test
    public void respectsAnInterruptedSearch() throws Exception {
        IAtomContainer query = parser.parseSmiles("CCO");
        IAtomContainer target = parser.parseSmiles("COC");
        Thread.currentThread().interrupt();
        try {
            CDKMCSMapping result = search(query, target);
            assertFalse(result.isSearchComplete());
            assertEquals(0, result.getMappingCount());
            assertTrue(Thread.currentThread().isInterrupted());
        } finally {
            Thread.interrupted();
        }
    }

    private static MCS.Options options() {
        MCS.Options options = new MCS.Options();
        options.timeoutMillis = 1_000L;
        return options;
    }

    private static CDKMCSMapping search(IAtomContainer query, IAtomContainer target) throws Exception {
        MCS.Options options = options();
        return new CDKMCSMapping(query, target, AtomBondMatcher.atomMatcher(false, false),
                AtomBondMatcher.bondMatcher(false, false), options, options.timeoutMillis);
    }
}
