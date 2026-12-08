/*
 * Copyright (c) 2018-2026. BioInception Labs Pvt. Ltd.
 */
package com.bioinceptionlabs.reactionblast.mechanism;

import com.bioinceptionlabs.reactionblast.mapping.IMappingAlgorithm;
import java.util.List;
import java.util.concurrent.CompletableFuture;
import java.util.concurrent.ExecutionException;
import org.junit.Test;
import org.openscience.cdk.exception.CDKException;
import org.openscience.cdk.silent.SilentChemObjectBuilder;
import org.openscience.cdk.smiles.SmilesParser;

import static com.bioinceptionlabs.reactionblast.mechanism.ReactionMechanismTool.collectMappingSolutions;
import static com.bioinceptionlabs.reactionblast.mechanism.ReactionMechanismTool.estimateQuickScore;
import static java.util.concurrent.CompletableFuture.completedFuture;
import static java.util.concurrent.CompletableFuture.failedFuture;
import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertSame;
import static org.junit.Assert.assertThrows;
import static org.junit.Assert.assertTrue;
import static org.openscience.smsd.ExtAtomContainerManipulator.aromatizeMolecule;

public class MappingCandidateEvaluationTest {

    @Test
    public void keepsSuccessfulCandidatesInRankOrder() throws Exception {
        MappingSolution rings = solution(IMappingAlgorithm.RINGS);
        MappingSolution min = solution(IMappingAlgorithm.MIN);
        var candidates = List.of(
                CompletableFuture.<MappingSolution>failedFuture(new CDKException("Matrix construction failed")),
                completedFuture(rings),
                CompletableFuture.<MappingSolution>failedFuture(new CDKException("Bond changes could not be scored")),
                completedFuture(min));

        assertEquals(List.of(rings, min), collectMappingSolutions(candidates));
    }

    @Test
    public void reportsFirstFailureWhenEveryCandidateFails() {
        CDKException cause = new CDKException("Matrix construction failed");
        ExecutionException failure = assertThrows(ExecutionException.class, () -> collectMappingSolutions(
                List.of(failedFuture(cause), failedFuture(new CDKException("Bond changes could not be scored")))));

        assertSame(cause, failure.getCause());
    }

    @Test
    public void propagatesFatalErrors() {
        AssertionError cause = new AssertionError("Candidate evaluation invariant failed");
        AssertionError failure = assertThrows(AssertionError.class, () -> collectMappingSolutions(
                List.of(completedFuture(solution(IMappingAlgorithm.MIN)), failedFuture(cause))));

        assertSame(cause, failure);
    }

    @Test
    public void preservesCallerInterruption() {
        Thread.currentThread().interrupt();
        try {
            assertThrows(InterruptedException.class, () -> collectMappingSolutions(
                    List.of(new CompletableFuture<>())));
            assertTrue(Thread.currentThread().isInterrupted());
        } finally {
            Thread.interrupted();
        }
    }

    @Test
    public void alternateKekuleFormsHaveNoQuickBondOrderChanges() throws Exception {
        var parser = new SmilesParser(SilentChemObjectBuilder.getInstance());
        var reaction = parser.parseReactionSmiles("[CH:1]1=[CH:2][CH:3]=[CH:4][CH:5]=[CH:6]1"
                + ">>[CH:1]1[CH:2]=[CH:3][CH:4]=[CH:5][CH:6]=1");
        var reactant = reaction.getReactants().getAtomContainer(0);
        var product = reaction.getProducts().getAtomContainer(0);
        aromatizeMolecule(reactant);
        aromatizeMolecule(product);

        assertEquals(0, estimateQuickScore(reaction, null).orderChangeEstimate());

        product.getBond(0).setIsInRing(false);
        assertEquals(1, estimateQuickScore(reaction, null).orderChangeEstimate());

        product.getBond(0).setOrder(reactant.getBond(0).getOrder());
        assertEquals(0, estimateQuickScore(reaction, null).orderChangeEstimate());
    }

    @Test
    public void etheneHydrogenationHasAQuickBondOrderChange() throws Exception {
        var parser = new SmilesParser(SilentChemObjectBuilder.getInstance());
        var reaction = parser.parseReactionSmiles("[CH2:1]=[CH2:2]>>[CH3:1][CH3:2]");

        assertEquals(1, estimateQuickScore(reaction, null).orderChangeEstimate());
    }

    private static MappingSolution solution(IMappingAlgorithm algorithm) {
        return new MappingSolution(null, algorithm, null, null, 0, 0, 0, 0, 0, 0, 0, 0);
    }
}
