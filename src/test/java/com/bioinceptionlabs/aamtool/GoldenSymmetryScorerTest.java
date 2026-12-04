/*
 * Copyright (c) 2018-2026. BioInception Labs Pvt. Ltd.
 */
package com.bioinceptionlabs.aamtool;

import java.util.HashMap;
import java.util.Map;
import org.junit.Test;
import org.openscience.cdk.interfaces.IReaction;
import org.openscience.cdk.silent.SilentChemObjectBuilder;
import org.openscience.cdk.smiles.SmilesParser;

import static com.bioinceptionlabs.aamtool.GoldenDatasetBenchmarkTest.assignBenchmarkAtomIds;
import static com.bioinceptionlabs.aamtool.GoldenDatasetBenchmarkTest.extractBondChanges;
import static com.bioinceptionlabs.aamtool.GoldenDatasetBenchmarkTest.extractMapByBenchmarkId;
import static org.junit.Assert.assertFalse;
import static org.junit.Assert.assertTrue;

public class GoldenSymmetryScorerTest {
    private static final String BUTANE = "[CH3:1][CH2:2][CH2:3][CH3:4]";

    @Test
    public void acceptsAConsistentReversal() throws Exception {
        IReaction reaction = reaction(BUTANE + ">>" + BUTANE);
        assertTrue(score(reaction, productOrder(3, 2, 1, 0)).atomMapping());
    }

    @Test
    public void rejectsAReversalOfOnlyTheTerminalAtoms() throws Exception {
        IReaction reaction = reaction(BUTANE + ">>" + BUTANE);
        assertFalse(score(reaction, productOrder(3, 1, 2, 0)).atomMapping());
    }

    @Test
    public void preservesIsotopeIdentity() throws Exception {
        String labelledButane = "[13CH3:1][CH2:2][CH2:3][CH3:4]";
        IReaction reaction = reaction(labelledButane + ">>" + labelledButane);
        assertFalse(score(reaction, productOrder(3, 2, 1, 0)).atomMapping());
    }

    @Test
    public void preservesTetrahedralStereoWhenSwappingComponents() throws Exception {
        String enantiomers = "[F:1][C@:2]([Cl:3])([Br:4])[I:5].[F:6][C@@:7]([Cl:8])([Br:9])[I:10]";
        IReaction reaction = reaction(enantiomers + ">>" + enantiomers);
        Map<String, String> prediction = new HashMap<>();
        for (int atom = 0; atom < 5; atom++) {
            prediction.put("R:0:" + atom, "P:1:" + atom);
            prediction.put("R:1:" + atom, "P:0:" + atom);
        }
        assertFalse(score(reaction, prediction).atomMapping());
    }

    @Test
    public void recognisesEquivalentCleavagesWithDifferentAtomMaps() throws Exception {
        IReaction reaction = reaction(BUTANE + ">>[CH4:1].[13CH3:2][CH2:3][CH3:4]");
        Map<String, String> prediction = Map.of("R:0:0", "P:1:0", "R:0:1", "P:1:1",
                "R:0:2", "P:1:2", "R:0:3", "P:0:0");
        GoldenSymmetryScorer.Result result = score(reaction, prediction);
        assertFalse(result.atomMapping());
        assertTrue(result.bondChanges());
    }

    @Test
    public void recognisesEquivalentPartialMaps() throws Exception {
        IReaction reaction = reaction("[CH3:1]C>>[CH4:1]");
        assertTrue(score(reaction, Map.of("R:0:1", "P:0:0")).atomMapping());
    }

    private static IReaction reaction(String smiles) throws Exception {
        IReaction reaction = new SmilesParser(SilentChemObjectBuilder.getInstance()).parseReactionSmiles(smiles);
        assignBenchmarkAtomIds(reaction);
        return reaction;
    }

    private static Map<String, String> productOrder(int... productPositions) {
        Map<String, String> prediction = new HashMap<>();
        for (int reactantPosition = 0; reactantPosition < productPositions.length; reactantPosition++) {
            prediction.put("R:0:" + reactantPosition, "P:0:" + productPositions[reactantPosition]);
        }
        return prediction;
    }

    private static GoldenSymmetryScorer.Result score(IReaction reaction, Map<String, String> prediction)
            throws CloneNotSupportedException {
        Map<String, String> reference = extractMapByBenchmarkId(reaction);
        return GoldenSymmetryScorer.compare(reaction, reference, prediction,
                extractBondChanges(reaction, reference), extractBondChanges(reaction, prediction));
    }
}
