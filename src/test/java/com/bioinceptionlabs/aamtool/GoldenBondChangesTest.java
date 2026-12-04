/*
 * Copyright (c) 2018-2026. BioInception Labs Pvt. Ltd.
 */
package com.bioinceptionlabs.aamtool;

import java.util.Set;
import org.junit.Test;
import org.openscience.cdk.interfaces.IReaction;
import org.openscience.cdk.silent.SilentChemObjectBuilder;
import org.openscience.cdk.smiles.SmilesParser;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertTrue;

public class GoldenBondChangesTest {

    @Test
    public void retainedBondWithReorderedProductAtoms() throws Exception {
        assertTrue(changes("[CH3:11][OH:37]>>[OH:37][CH3:11]").isEmpty());
    }

    @Test
    public void recordsBothOrdersOfChangedBond() throws Exception {
        var atoms = new GoldenDatasetBenchmarkTest.AtomPair("R:0:0", "R:0:1");
        assertEquals(Set.of(new GoldenDatasetBenchmarkTest.BondChange(atoms, "DOUBLE", "TRIPLE")),
                changes("[CH2:1]=[CH2:2]>>[CH:1]#[CH:2]"));
    }

    @Test
    public void recordsFormationAndIgnoresBondsWithUnmappedEndpoints() throws Exception {
        var atoms = new GoldenDatasetBenchmarkTest.AtomPair("R:0:0", "R:1:0");
        assertEquals(Set.of(new GoldenDatasetBenchmarkTest.BondChange(atoms, null, "SINGLE")),
                changes("[CH3:1].[OH:2].OO>>[CH3:1][OH:2].O"));
    }

    @Test
    public void recordsCleavageBetweenMappedAtoms() throws Exception {
        var atoms = new GoldenDatasetBenchmarkTest.AtomPair("R:0:0", "R:0:1");
        assertEquals(Set.of(new GoldenDatasetBenchmarkTest.BondChange(atoms, "SINGLE", null)),
                changes("[CH3:1][OH:2]>>[CH3:1].[OH:2]"));
    }

    private static Set<GoldenDatasetBenchmarkTest.BondChange> changes(String smiles) throws Exception {
        SmilesParser parser = new SmilesParser(SilentChemObjectBuilder.getInstance());
        IReaction reaction = parser.parseReactionSmiles(smiles);
        GoldenDatasetBenchmarkTest.assignBenchmarkAtomIds(reaction);
        return GoldenDatasetBenchmarkTest.extractBondChanges(reaction,
                GoldenDatasetBenchmarkTest.extractMapByBenchmarkId(reaction));
    }
}
