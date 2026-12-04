/*
 * Copyright (c) 2018-2026. BioInception Labs Pvt. Ltd.
 */
package com.bioinceptionlabs.aamtool;

import java.util.Map;
import org.junit.Test;
import org.openscience.cdk.interfaces.IReaction;
import org.openscience.cdk.silent.SilentChemObjectBuilder;
import org.openscience.cdk.smiles.SmilesParser;

import static com.bioinceptionlabs.aamtool.GoldenDatasetBenchmarkTest.assignBenchmarkAtomIds;
import static com.bioinceptionlabs.aamtool.GoldenDatasetBenchmarkTest.atomsById;
import static com.bioinceptionlabs.aamtool.GoldenDatasetBenchmarkTest.isCompleteMapping;
import static com.bioinceptionlabs.aamtool.GoldenDatasetBenchmarkTest.isHeavyAtomBalanced;
import static org.junit.Assert.assertFalse;
import static org.junit.Assert.assertTrue;

public class GoldenCompleteMappingTest {
    @Test
    public void treatsHydrogenLabelsAsOptional() throws Exception {
        assertTrue(isComplete("[CH3][H]>>[CH3][H]", Map.of("R:0:0", "P:0:0")));
    }

    @Test
    public void requiresWildcardCoverageOnBothSides() throws Exception {
        Map<String, String> carbonOnly = Map.of("R:0:0", "P:0:0");
        assertFalse(isComplete("[CH3]*>>[CH4]", carbonOnly));
        assertFalse(isComplete("[CH4]>>[CH3]*", carbonOnly));
        assertTrue(isComplete("[CH3]*>>*[CH3]", Map.of("R:0:0", "P:0:1", "R:0:1", "P:0:0")));
    }

    @Test
    public void requiresMappedIsotopeIdentity() throws Exception {
        Map<String, String> atomMap = Map.of("R:0:0", "P:0:0");
        assertFalse(isComplete("[13CH4]>>[CH4]", atomMap));
        assertTrue(isComplete("[13CH4]>>[13CH4]", atomMap));
    }

    @Test
    public void balancesHeavyAtomsByElementIgnoringHydrogen() throws Exception {
        SmilesParser parser = new SmilesParser(SilentChemObjectBuilder.getInstance());
        assertTrue(isHeavyAtomBalanced(parser.parseReactionSmiles("[H]OC>>CO")));
        assertFalse(isHeavyAtomBalanced(parser.parseReactionSmiles("CO>>CN")));
        assertFalse(isHeavyAtomBalanced(parser.parseReactionSmiles("CCO>>CO")));
    }

    private static boolean isComplete(String smiles, Map<String, String> atomMap) throws Exception {
        IReaction reaction = new SmilesParser(SilentChemObjectBuilder.getInstance()).parseReactionSmiles(smiles);
        assignBenchmarkAtomIds(reaction);
        return isCompleteMapping(atomsById(reaction.getReactants()), atomsById(reaction.getProducts()), atomMap);
    }
}
