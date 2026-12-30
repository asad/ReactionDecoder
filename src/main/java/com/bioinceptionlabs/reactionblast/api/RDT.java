/*
 * Copyright (C) 2007-2026 Syed Asad Rahman <info@bioinceptionlabs.com>.
 *
 * This library is free software; you can redistribute it and/or
 * modify it under the terms of the GNU Lesser General Public
 * License as published by the Free Software Foundation; either
 * version 2.1 of the License, or (at your option) any later version.
 *
 * This library is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
 * Lesser General Public License for more details.
 *
 * You should have received a copy of the GNU Lesser General Public
 * License along with this library; if not, write to the Free Software
 * Foundation, Inc., 51 Franklin Street, Fifth Floor, Boston,
 * MA 02110-1301  USA
 */
package com.bioinceptionlabs.reactionblast.api;

import java.util.ArrayList;
import java.util.List;

import org.openscience.cdk.interfaces.IReaction;
import org.openscience.cdk.silent.SilentChemObjectBuilder;
import org.openscience.cdk.smiles.SmilesParser;
import org.openscience.cdk.tools.ILoggingTool;
import org.openscience.cdk.tools.LoggingToolFactory;
import com.bioinceptionlabs.reactionblast.fingerprints.IPatternFingerprinter;
import com.bioinceptionlabs.reactionblast.mechanism.BondChangeCalculator;
import com.bioinceptionlabs.reactionblast.mechanism.MappingSolution;
import com.bioinceptionlabs.reactionblast.mechanism.ReactionMechanismTool;
import com.bioinceptionlabs.reactionblast.tools.StandardizeReaction;

/**
 * Maps and compares reactions given as SMILES.
 *
 * <pre>
 * ReactionResult result = RDT.map("CC(=O)O.OCC>>CC(=O)OCC.O");
 * System.out.println(result.getMappedSmiles());
 * System.out.println(result.getFormedCleavedBonds());
 * System.out.println(result.getTotalBondChanges());
 * </pre>
 *
 * @author Syed Asad Rahman <info@bioinceptionlabs.com>
 */
public final class RDT {

    private static final ILoggingTool LOGGER = LoggingToolFactory.createLoggingTool(RDT.class);

    private RDT() {}

    /**
     * Map a reaction from SMILES and extract bond changes.
     *
     * @param reactionSmiles reaction SMILES (reactants>>products)
     * @return ReactionResult with mapping, bond changes, and fingerprints
     * @throws IllegalArgumentException if SMILES is invalid
     */
    public static ReactionResult map(String reactionSmiles) {
        return map(reactionSmiles, true, true);
    }

    /**
     * Map a reaction with control over stereo perception and ring handling.
     *
     * @param reactionSmiles reaction SMILES (reactants>>products)
     * @param generate2D perceive 2D stereo centers
     * @param complexMapping handle ring system mapping
     * @return ReactionResult with mapping, bond changes, and fingerprints
     * @throws IllegalArgumentException if SMILES is invalid
     */
    public static ReactionResult map(String reactionSmiles, boolean generate2D, boolean complexMapping) {
        if (reactionSmiles == null || !reactionSmiles.contains(">>")) {
            throw new IllegalArgumentException("Invalid reaction SMILES: must contain '>>'");
        }
        try {
            SmilesParser sp = new SmilesParser(SilentChemObjectBuilder.getInstance());
            IReaction reaction = sp.parseReactionSmiles(reactionSmiles);
            reaction.setID("RDT_" + Integer.toHexString(reactionSmiles.hashCode()));

            boolean corrected = AromaticMapping.assignOrders(reaction, reactionSmiles);
            MappingSolution solution = mapReaction(reaction, generate2D, complexMapping);
            BondChangeCalculator changes = solution == null ? null : solution.getBondChangeCalculator();
            if (corrected && solution != null) {
                // A Kekulé form can bias the match towards one orientation of a ring.
                try {
                    if (AromaticMapping.preservesMaximumBonds(solution.getReaction())) {
                        return extractResult(solution, changes, reactionSmiles, false);
                    }
                    IReaction aromatic = sp.parseReactionSmiles(reactionSmiles);
                    aromatic.setID(reaction.getID());
                    MappingSolution alternative = mapReaction(aromatic, generate2D, complexMapping);
                    if (alternative != null) {
                        BondChangeCalculator revised = AromaticMapping.compare(
                                solution.getReaction(), alternative.getReaction(), reactionSmiles, generate2D);
                        if (revised != null) {
                            return extractResult(alternative, revised, reactionSmiles, true);
                        }
                    }
                } catch (Exception ex) {
                    LOGGER.warn("Could not check the alternative aromatic mapping", ex);
                }
            }
            return extractResult(solution, changes, reactionSmiles, false);
        } catch (Exception e) {
            throw new RuntimeException("Mapping failed for: " + reactionSmiles, e);
        }
    }

    /**
     * Compare two reactions for similarity based on bond change fingerprints.
     *
     * @param smiles1 first reaction SMILES
     * @param smiles2 second reaction SMILES
     * @return Tanimoto similarity (0.0 = no overlap, 1.0 = identical changes)
     */
    public static double compare(String smiles1, String smiles2) {
        ReactionResult r1 = map(smiles1);
        ReactionResult r2 = map(smiles2);
        return r1.similarity(r2);
    }

    private static MappingSolution mapReaction(IReaction reaction, boolean generate2D,
            boolean complexMapping) throws Exception {
        return new ReactionMechanismTool(reaction, true, generate2D, false, complexMapping,
                true, new StandardizeReaction()).getSelectedSolution();
    }

    private static ReactionResult extractResult(MappingSolution solution,
            BondChangeCalculator bcc, String inputSmiles, boolean verify) throws Exception {
        if (solution == null) {
            return new ReactionResult(inputSmiles, null, 0, 0, 0,
                    new ArrayList<>(), new ArrayList<>(), new ArrayList<>(),
                    new ArrayList<>(), "NONE");
        }

        List<String> formedCleaved;
        List<String> orderChanges;
        List<String> stereoChanges;
        List<String> reactionCentre;
        try {
            formedCleaved = extractFeatures(bcc.getFormedCleavedWFingerprint());
            orderChanges = extractFeatures(bcc.getOrderChangesWFingerprint());
            stereoChanges = extractFeatures(bcc.getStereoChangesWFingerprint());
            reactionCentre = extractFeatures(bcc.getReactionCenterWFingerprint());
        } catch (Exception e) {
            if (verify) throw e;
            formedCleaved = new ArrayList<>();
            orderChanges = new ArrayList<>();
            stereoChanges = new ArrayList<>();
            reactionCentre = new ArrayList<>();
        }

        String mappedSmiles = null;
        try {
            org.openscience.cdk.smiles.SmilesGenerator sg = new org.openscience.cdk.smiles.SmilesGenerator(
                    org.openscience.cdk.smiles.SmiFlavor.Stereo | org.openscience.cdk.smiles.SmiFlavor.AtomAtomMap);
            mappedSmiles = sg.create(bcc.getReaction());
            if (verify && (mappedSmiles == null || mappedSmiles.isBlank())) {
                throw new IllegalStateException("Empty mapped reaction");
            }
        } catch (Exception ex) {
            if (verify) throw ex;
        }

        String algorithm = solution.getAlgorithmID() != null
                ? solution.getAlgorithmID().name() : "UNKNOWN";

        return new ReactionResult(
                inputSmiles,
                mappedSmiles,
                weightSum(formedCleaved),
                weightSum(orderChanges),
                weightSum(stereoChanges),
                formedCleaved,
                orderChanges,
                stereoChanges,
                reactionCentre,
                algorithm);
    }

    private static List<String> extractFeatures(IPatternFingerprinter fp) {
        List<String> features = new ArrayList<>();
        if (fp != null) {
            for (var feature : fp.getFeatures()) {
                features.add(feature.getPattern() + ":" + (int) feature.getWeight());
            }
        }
        return features;
    }

    /** Sum the integer weights encoded in "PATTERN:N" feature strings. */
    private static int weightSum(List<String> features) {
        int total = 0;
        for (String f : features) {
            int colon = f.lastIndexOf(':');
            if (colon > 0) {
                try { total += Integer.parseInt(f.substring(colon + 1)); }
                catch (NumberFormatException e) { total += 1; }
            } else {
                total += 1;
            }
        }
        return total;
    }
}
