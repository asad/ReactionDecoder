/*
 * Copyright (c) 2026. BioInception Labs Pvt. Ltd.
 */
package com.bioinceptionlabs.reactionblast.mapping;

import com.bioinceptionlabs.reactionblast.mechanism.MappingSolution;
import com.bioinceptionlabs.reactionblast.mechanism.ReactionMechanismTool;
import org.junit.Test;
import org.openscience.cdk.silent.SilentChemObjectBuilder;
import org.openscience.cdk.smiles.SmilesParser;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertNotNull;
import static org.junit.Assert.assertTrue;

public class TransporterMappingTest {
    @Test
    public void preservesUnchangedComponentsWithReorderedProducts() throws Exception {
        MappingSolution result = map("CC.CCO>>OCC.CC");
        assertEquals(5, result.getReaction().getMappingCount());
        assertEquals(0, result.getTotalBondChanges());
    }

    @Test
    public void mapsEachCopyOfAnUnchangedComponent() throws Exception {
        MappingSolution result = map("CC.CCO.CC>>OCC.CC.CC");
        assertEquals(7, result.getReaction().getMappingCount());
        assertEquals(0, result.getTotalBondChanges());
    }

    @Test
    public void preservesBondsDuringIsomerisationWithASpectator() throws Exception {
        MappingSolution result = map("CC.C/C=C/C>>CC.C/C=C\\C");
        assertEquals(6, result.getReaction().getMappingCount());
        assertEquals(0, result.getTotalBondChanges());
        assertEquals(1, result.getBondChangeCalculator().getStereoChangesWFingerprint().getFeatureCount());
    }

    @Test
    public void keepsTheBondChangeWhenOnlyOneComponentIsUnchanged() throws Exception {
        MappingSolution result = map("CC.CCO>>CC.CC=O");
        assertTrue(result.getTotalBondChanges() > 0);
    }

    private static MappingSolution map(String smiles) throws Exception {
        var parser = new SmilesParser(SilentChemObjectBuilder.getInstance());
        var mechanism = new ReactionMechanismTool(parser.parseReactionSmiles(smiles),
                true, true, false, true, true);
        MappingSolution result = mechanism.getSelectedSolution();
        assertNotNull(result);
        return result;
    }
}
