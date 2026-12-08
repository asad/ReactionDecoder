/*
 * Copyright (c) 2026. BioInception Labs Pvt. Ltd.
 */
package com.bioinceptionlabs.reactionblast.mapping;

import com.bioinceptionlabs.reactionblast.mechanism.MappingSolution;
import com.bioinceptionlabs.reactionblast.mechanism.ReactionMechanismTool;
import com.bioinceptionlabs.reactionblast.tools.StandardizeReaction;
import java.util.Set;
import org.junit.Test;
import org.openscience.cdk.interfaces.IMapping;
import org.openscience.cdk.silent.SilentChemObjectBuilder;
import org.openscience.cdk.smiles.SmilesParser;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertFalse;
import static org.junit.Assert.assertNotNull;
import static org.junit.Assert.assertTrue;
import static org.openscience.cdk.CDKConstants.ATOM_ATOM_MAPPING;
import static com.bioinceptionlabs.reactionblast.mapping.IMappingAlgorithm.MAX;
import static com.bioinceptionlabs.reactionblast.mapping.IMappingAlgorithm.MIN;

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

    @Test
    public void checksInputBalanceByHeavyElement() throws Exception {
        var parser = new SmilesParser(SilentChemObjectBuilder.getInstance());
        assertTrue(CallableAtomMappingTool.isHeavyAtomBalanced(
                parser.parseReactionSmiles("[H]OC.[Na+]>>C=O.[Na+]")));
        assertFalse(CallableAtomMappingTool.isHeavyAtomBalanced(
                parser.parseReactionSmiles("[H]OC.[Na+]>>C=O")));
        assertFalse(CallableAtomMappingTool.isHeavyAtomBalanced(
                parser.parseReactionSmiles("CO>>CN")));
    }

    @Test
    public void comparesACompleteBalancedMapWithOneAlternative() throws Exception {
        var parser = new SmilesParser(SilentChemObjectBuilder.getInstance());
        var mapper = new CallableAtomMappingTool(parser.parseReactionSmiles("CCO>>CC=O"),
                new StandardizeReaction(), true, false);

        assertEquals(Set.of(MIN, MAX), mapper.getSolutions().keySet());
    }

    @Test
    public void requiresActualHeavyAtomPairsBeforeAcceptingFirstPass() throws Exception {
        var builder = SilentChemObjectBuilder.getInstance();
        var reaction = new SmilesParser(builder).parseReactionSmiles("CCO>>CC=O");
        var reactant = reaction.getReactants().getAtomContainer(0);
        var product = reaction.getProducts().getAtomContainer(0);
        for (int atomIndex = 0; atomIndex < 2; atomIndex++) {
            var reactantAtom = reactant.getAtom(atomIndex);
            var productAtom = product.getAtom(atomIndex);
            reactantAtom.setProperty(ATOM_ATOM_MAPPING, atomIndex + 1);
            productAtom.setProperty(ATOM_ATOM_MAPPING, atomIndex + 1);
            reaction.addMapping(builder.newInstance(IMapping.class, reactantAtom, productAtom));
        }
        var reactantOxygen = reactant.getAtom(2);
        var productOxygen = product.getAtom(2);
        reactantOxygen.setProperty(ATOM_ATOM_MAPPING, 3);
        productOxygen.setProperty(ATOM_ATOM_MAPPING, 4);

        assertFalse(CallableAtomMappingTool.isMappingAcceptable(reaction));

        productOxygen.setProperty(ATOM_ATOM_MAPPING, 3);
        reaction.addMapping(builder.newInstance(IMapping.class, reactantOxygen, productOxygen));
        assertTrue(CallableAtomMappingTool.isMappingAcceptable(reaction));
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
