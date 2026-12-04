/*
 * Copyright (c) 2026. BioInception Labs Pvt. Ltd.
 */
package com.bioinceptionlabs.reactionblast.mapping;

import com.bioinceptionlabs.reactionblast.tools.StandardizeReaction;
import org.junit.Test;
import org.openscience.cdk.interfaces.IReaction;
import org.openscience.cdk.silent.SilentChemObjectBuilder;
import org.openscience.cdk.smiles.SmilesParser;

import static org.junit.Assert.assertTrue;

public class CallableAtomMappingCancellationTest {
    @Test
    public void stopsMappingAfterAnInterruptDuringStandardisation() throws Exception {
        assertCancelled(new StandardizeReaction() {
            @Override
            public IReaction standardize(IReaction reaction) throws Exception {
                IReaction standardized = super.standardize(reaction);
                Thread.currentThread().interrupt();
                return standardized;
            }
        });
    }

    @Test
    public void restoresInterruptAfterStandardisationThrows() throws Exception {
        assertCancelled(new StandardizeReaction() {
            @Override
            public IReaction standardize(IReaction reaction) throws InterruptedException {
                throw new InterruptedException();
            }
        });
    }

    private static void assertCancelled(StandardizeReaction standardizer) throws Exception {
        var parser = new SmilesParser(SilentChemObjectBuilder.getInstance());
        IReaction reaction = parser.parseReactionSmiles("CCO>>CC=O");
        try {
            var mapping = new CallableAtomMappingTool(reaction, standardizer, true, false);
            assertTrue(Thread.currentThread().isInterrupted());
            assertTrue(mapping.getSolutions().isEmpty());
        } finally {
            Thread.interrupted();
        }
    }
}
