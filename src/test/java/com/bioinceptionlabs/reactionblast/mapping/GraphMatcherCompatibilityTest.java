/*
 * Copyright (c) 2018-2026. BioInception Labs Pvt. Ltd.
 */
package com.bioinceptionlabs.reactionblast.mapping;

import com.bioinceptionlabs.reactionblast.mapping.ReactionContainer.BestMatchContainer;
import com.bioinceptionlabs.reactionblast.mapping.ReactionContainer.HydrogenFreeFingerPrintContainer;
import com.bioinceptionlabs.reactionblast.mapping.algorithm.GameTheoryEngine.GameTheoryMatrix;
import com.bioinceptionlabs.reactionblast.mapping.algorithm.Holder;
import java.util.Arrays;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Set;
import org.junit.Test;
import org.openscience.cdk.interfaces.IAtom;
import org.openscience.cdk.interfaces.IAtomContainer;
import org.openscience.cdk.interfaces.IBond;
import org.openscience.cdk.interfaces.IReaction;
import org.openscience.cdk.silent.SilentChemObjectBuilder;
import org.openscience.cdk.smiles.SmilesParser;
import org.openscience.smsd.AtomAtomMapping;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertFalse;
import static org.junit.Assert.assertNotEquals;
import static org.junit.Assert.assertNotNull;
import static org.junit.Assert.assertThrows;

public class GraphMatcherCompatibilityTest {

    @Test
    public void rejectsAStaleMapBeforeRemovingAnyAtoms() throws Exception {
        var builder = SilentChemObjectBuilder.getInstance();
        var parser = new SmilesParser(builder);
        var reactant = parser.parseSmiles("CC");
        var product = parser.parseSmiles("CC");
        var staleReactant = parser.parseSmiles("C");
        relabelAtoms(reactant, 1);
        relabelAtoms(product, 10);
        relabelAtoms(staleReactant, 20);

        var matcher = new GraphMatcher.GraphMatching("stale-pair", reactant, product, "", true);
        var savedMapping = GraphMatcher.GraphMatching.class.getDeclaredField("bestAtomMappingList");
        savedMapping.setAccessible(true);
        var pairs = new LinkedHashMap<IAtom, IAtom>();
        pairs.put(reactant.getAtom(0), product.getAtom(0));
        pairs.put(staleReactant.getAtom(0), product.getAtom(1));
        savedMapping.set(matcher, pairs);
        var reaction = builder.newInstance(IReaction.class);

        assertThrows(RuntimeException.class, () -> matcher.removeMatchedAtomsAndUpdateAAM(reaction));
        assertEquals(2, reactant.getAtomCount());
        assertEquals(2, product.getAtomCount());
        assertEquals(0, reaction.getMappingCount());
    }

    @Test
    public void clearsCachedAtomPairsForAnExhaustedFragment() throws Exception {
        var builder = SilentChemObjectBuilder.getInstance();
        var reaction = new SmilesParser(builder).parseReactionSmiles("CC>>CC");
        reaction.setID("exhausted-fragment");
        var matrix = new GameTheoryMatrix(IMappingAlgorithm.MAX, reaction, true);
        var holder = matrix.getMatrixHolder();
        var reactant = holder.getReactionContainer().getEduct(0);
        var product = holder.getReactionContainer().getProduct(0);
        var pairs = new AtomAtomMapping(reactant, product);
        pairs.put(reactant.getAtom(0), product.getAtom(0));
        holder.getBestMatchContainer().putBestMapping(0, 0, pairs);
        holder.getGraphSimilarityMatrix().setValue(0, 0, 0.5);
        holder.getReactionContainer().putEduct(0, builder.newAtomContainer());

        matrix.UpdateMatrix(List.of(), holder, true);

        assertFalse(holder.getBestMatchContainer().containsKey(0, 0));
        assertEquals(0.0, holder.getGraphSimilarityMatrix().getValue(0, 0), 0.0);
    }

    @Test
    public void mcsThreadRepairsLegacyAromaticFlags() throws Exception {
        SmilesParser smilesParser = new SmilesParser(SilentChemObjectBuilder.getInstance());
        IAtomContainer query = smilesParser.parseSmiles("c1ccccc1");
        IAtomContainer target = smilesParser.parseSmiles("c1ccccc1");
        query.setID("query");
        target.setID("target");

        for (IAtom atom : query.atoms()) {
            atom.setIsAromatic(false);
        }
        for (IBond bond : query.bonds()) {
            bond.setIsAromatic(true);
        }
        for (IAtom atom : target.atoms()) {
            atom.setIsAromatic(false);
        }
        for (IBond bond : target.bonds()) {
            bond.setIsAromatic(true);
        }

        GraphMatcher.MCSThread thread = new GraphMatcher.MCSThread(
                IMappingAlgorithm.MAX, 0, 0, query, target,
                "test-reaction", IMappingAlgorithm.MAX.name(), 1);
        GraphMatcher.MCSSolution solution = thread.call();

        assertNotNull(solution);
        assertEquals(6, solution.getAtomAtomMapping().getCount());
    }

    @Test
    public void mcsThreadShortCircuitsSingleAtomFragments() throws Exception {
        SmilesParser smilesParser = new SmilesParser(SilentChemObjectBuilder.getInstance());
        IAtomContainer query = smilesParser.parseSmiles("C");
        IAtomContainer target = smilesParser.parseSmiles("CC");
        query.setID("query");
        target.setID("target");
        relabelAtoms(query, 1);
        relabelAtoms(target, 10);

        GraphMatcher.MCSThread thread = new GraphMatcher.MCSThread(
                IMappingAlgorithm.MAX, 0, 0, query, target,
                "test-reaction", IMappingAlgorithm.MAX.name(), 1);
        GraphMatcher.MCSSolution solution = thread.call();

        assertNotNull(solution);
        assertEquals(1, solution.getAtomAtomMapping().getCount());
    }

    @Test
    public void mcsThreadReturnsEmptyWhenFragmentsShareNoAtoms() throws Exception {
        SmilesParser smilesParser = new SmilesParser(SilentChemObjectBuilder.getInstance());
        IAtomContainer query = smilesParser.parseSmiles("N");
        IAtomContainer target = smilesParser.parseSmiles("O");
        query.setID("query");
        target.setID("target");
        relabelAtoms(query, 1);
        relabelAtoms(target, 10);

        GraphMatcher.MCSThread thread = new GraphMatcher.MCSThread(
                IMappingAlgorithm.MAX, 0, 0, query, target,
                "test-reaction", IMappingAlgorithm.MAX.name(), 1);
        GraphMatcher.MCSSolution solution = thread.call();

        assertNotNull(solution);
        assertEquals(0, solution.getAtomAtomMapping().getCount());
    }

    @Test
    public void cdkMcsUsesASeparateCacheFromSmsd() throws Exception {
        SmilesParser parser = new SmilesParser(SilentChemObjectBuilder.getInstance());
        IAtomContainer query = parser.parseSmiles("CCO");
        IAtomContainer target = parser.parseSmiles("COC");
        relabelAtoms(query, 1);
        relabelAtoms(target, 10);
        String smsdId = "cache-smsd";
        String cdkId = "cache-cdk";
        MappingDiagnostics.resetReaction(smsdId);
        MappingDiagnostics.resetReaction(cdkId);

        GraphMatcher.MCSThread smsd = new GraphMatcher.MCSThread(
                IMappingAlgorithm.MAX, 0, 0, query, target, smsdId, IMappingAlgorithm.MAX.name(), 1);
        GraphMatcher.MCSThread cdk = new GraphMatcher.MCSThread(
                IMappingAlgorithm.MAX, 0, 0, query, target, cdkId, IMappingAlgorithm.MAX.name(), 1, true);

        assertEquals(2, smsd.mcs().getAtomAtomMapping().getCount());
        assertEquals(2, cdk.mcs().getAtomAtomMapping().getCount());
        assertEquals(0, MappingDiagnostics.snapshot(smsdId).cdkMcsSearches);
        MappingDiagnostics.ReactionSnapshot cdkSnapshot = MappingDiagnostics.snapshot(cdkId);
        assertEquals(1, cdkSnapshot.cdkMcsSearches);
        assertEquals(1, cdkSnapshot.cdkMcsResults);
    }

    @Test
    public void emptyCdkMcsFallsBackToSmsd() throws Exception {
        SmilesParser parser = new SmilesParser(SilentChemObjectBuilder.getInstance());
        IAtomContainer query = parser.parseSmiles("CC");
        IAtomContainer target = parser.parseSmiles("NN");
        relabelAtoms(query, 1);
        relabelAtoms(target, 10);
        String reactionId = "empty-cdk-mcs";
        MappingDiagnostics.resetReaction(reactionId);
        GraphMatcher.MCSThread thread = new GraphMatcher.MCSThread(
                IMappingAlgorithm.MAX, 0, 0, query, target, reactionId, IMappingAlgorithm.MAX.name(), 1, true);

        assertEquals(0, thread.mcs().getAtomAtomMapping().getCount());
        MappingDiagnostics.ReactionSnapshot snapshot = MappingDiagnostics.snapshot(reactionId);
        assertEquals(1, snapshot.cdkMcsSearches);
        assertEquals(0, snapshot.cdkMcsResults);
    }

    @Test
    public void structuralPairKeyIgnoresOccurrenceIdsButSeparatesModes() throws Exception {
        SmilesParser smilesParser = new SmilesParser(SilentChemObjectBuilder.getInstance());
        IAtomContainer queryA = smilesParser.parseSmiles("CCO");
        IAtomContainer targetA = smilesParser.parseSmiles("CCO");
        IAtomContainer queryB = smilesParser.parseSmiles("CCO");
        IAtomContainer targetB = smilesParser.parseSmiles("CCO");

        relabelAtoms(queryA, 1);
        relabelAtoms(targetA, 10);
        relabelAtoms(queryB, 100);
        relabelAtoms(targetB, 200);

        String maxKeyA = MappingKeyUtil.buildPairKey(
                queryA, targetA, IMappingAlgorithm.MAX.name(),
                false, true, false, false);
        String maxKeyB = MappingKeyUtil.buildPairKey(
                queryB, targetB, IMappingAlgorithm.MAX.name(),
                false, true, false, false);
        String ringsKey = MappingKeyUtil.buildPairKey(
                queryB, targetB, IMappingAlgorithm.RINGS.name(),
                false, false, true, true);

        assertEquals(maxKeyA, maxKeyB);
        assertNotEquals(maxKeyA, ringsKey);
    }

    @Test
    public void cachedAtomIndicesRequireTheSameAtomOrder() throws Exception {
        var parser = new SmilesParser(SilentChemObjectBuilder.getInstance());
        var ethanol = parser.parseSmiles("CCO");
        var reversed = parser.parseSmiles("OCC");
        String mode = IMappingAlgorithm.MAX.name();

        assertEquals(MappingKeyUtil.computeStructureKey(ethanol), MappingKeyUtil.computeStructureKey(reversed));
        String original = MappingKeyUtil.buildPairKey(ethanol, ethanol, mode, false, true, false, false);
        assertNotEquals(original, MappingKeyUtil.buildPairKey(reversed, ethanol, mode, false, true, false, false));
        assertNotEquals(original, MappingKeyUtil.buildPairKey(ethanol, reversed, mode, false, true, false, false));
    }

    @Test
    public void replicateMappingRebindsTemplateOntoDifferentOccurrenceAtomIds() throws Exception {
        SmilesParser smilesParser = new SmilesParser(SilentChemObjectBuilder.getInstance());
        IAtomContainer representativeQuery = smilesParser.parseSmiles("CCO");
        IAtomContainer representativeTarget = smilesParser.parseSmiles("CCO");
        IAtomContainer occurrenceQuery = smilesParser.parseSmiles("CCO");
        IAtomContainer occurrenceTarget = smilesParser.parseSmiles("CCO");

        relabelAtoms(representativeQuery, 1);
        relabelAtoms(representativeTarget, 10);
        relabelAtoms(occurrenceQuery, 101);
        relabelAtoms(occurrenceTarget, 201);

        representativeQuery.setID("R0");
        representativeTarget.setID("P0");
        occurrenceQuery.setID("R1");
        occurrenceTarget.setID("P1");

        AtomAtomMapping template = new AtomAtomMapping(representativeQuery, representativeTarget);
        for (int atomIndex = 0; atomIndex < representativeQuery.getAtomCount(); atomIndex++) {
            template.put(representativeQuery.getAtom(atomIndex), representativeTarget.getAtom(atomIndex));
        }

        GraphMatcher.MCSSolution templateSolution = new GraphMatcher.MCSSolution(
                0, 0, representativeQuery, representativeTarget, template);

        ReactionContainer reactionContainer = new ReactionContainer();
        reactionContainer.putEduct(0, representativeQuery);
        reactionContainer.putProduct(0, representativeTarget);
        reactionContainer.putEduct(1, occurrenceQuery);
        reactionContainer.putProduct(1, occurrenceTarget);

        Holder holder = new Holder(
                IMappingAlgorithm.MAX,
                "reaction",
                Arrays.asList("R0", "R1"),
                Arrays.asList("P0", "P1"),
                reactionContainer,
                new BestMatchContainer(),
                new HydrogenFreeFingerPrintContainer());

        GraphMatcher.MCSSolution replayed = GraphMatcher.replicateMappingOnContainers(
                holder,
                new GraphMatcher.Combination(1, 1),
                templateSolution);

        assertNotNull(replayed);
        assertEquals(3, replayed.getAtomAtomMapping().getCount());

        Set<String> mappedQueryIds = new HashSet<>();
        Set<String> mappedTargetIds = new HashSet<>();
        replayed.getAtomAtomMapping().getMappingsByAtoms().forEach((queryAtom, targetAtom) -> {
            mappedQueryIds.add(queryAtom.getID());
            mappedTargetIds.add(targetAtom.getID());
        });

        assertEquals(new HashSet<>(Arrays.asList("101", "102", "103")), mappedQueryIds);
        assertEquals(new HashSet<>(Arrays.asList("201", "202", "203")), mappedTargetIds);
    }

    private void relabelAtoms(IAtomContainer container, int startId) {
        int atomId = startId;
        for (IAtom atom : container.atoms()) {
            atom.setID(Integer.toString(atomId++));
        }
    }
}
