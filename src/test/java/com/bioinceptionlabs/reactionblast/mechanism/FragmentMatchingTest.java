/*
 * Copyright (c) 2026. BioInception Labs Pvt. Ltd.
 */
package com.bioinceptionlabs.reactionblast.mechanism;

import org.junit.Test;
import org.openscience.cdk.exception.CDKException;
import org.openscience.cdk.silent.SilentChemObjectBuilder;
import org.openscience.cdk.smiles.SmilesParser;

import static org.junit.Assert.assertEquals;

public class FragmentMatchingTest {
    @Test
    public void matchesSmilesAndSmartsFragments() throws Exception {
        var parser = new SmilesParser(SilentChemObjectBuilder.getInstance());
        var matcher = new MechanismHelpers.CountSubstructures(parser.parseSmiles("CCO"));

        assertEquals(2, matcher.substructureSize("CO"));
        assertEquals(2, matcher.substructureSize("[#6;D2][#8]"));
        assertEquals(0, matcher.substructureSize("[#7][#8]"));
    }

    @Test(expected = CDKException.class)
    public void reportsInvalidFragmentQueries() throws Exception {
        var parser = new SmilesParser(SilentChemObjectBuilder.getInstance());
        var matcher = new MechanismHelpers.CountSubstructures(parser.parseSmiles("CCO"));

        matcher.substructureSize("[#6");
    }
}
