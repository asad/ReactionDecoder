/*
 * Copyright (C) 2003-2026 Syed Asad Rahman <info@bioinceptionlabs.com>.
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
package com.bioinceptionlabs.reactionblast.mapping;

import java.io.Serializable;
import static java.lang.System.currentTimeMillis;
import static java.lang.System.getProperty;
import static java.util.Collections.unmodifiableMap;
import java.util.EnumMap;
import java.util.HashMap;
import java.util.Map;
import java.util.concurrent.CompletionService;
import java.util.concurrent.ExecutionException;
import java.util.concurrent.ExecutorCompletionService;
import java.util.concurrent.ExecutorService;
import java.util.concurrent.Executors;
import java.util.concurrent.ThreadFactory;

import org.openscience.cdk.graph.Cycles;
import org.openscience.cdk.interfaces.IAtom;
import org.openscience.cdk.interfaces.IAtomContainer;
import org.openscience.cdk.interfaces.IAtomContainerSet;
import org.openscience.cdk.interfaces.IReaction;
import org.openscience.cdk.tools.ILoggingTool;
import static org.openscience.cdk.tools.LoggingToolFactory.createLoggingTool;
import com.bioinceptionlabs.reactionblast.tools.StandardizeReaction;
import com.bioinceptionlabs.reactionblast.mapping.IMappingAlgorithm;
import static com.bioinceptionlabs.reactionblast.mapping.IMappingAlgorithm.MAX;
import static com.bioinceptionlabs.reactionblast.mapping.IMappingAlgorithm.MIN;
import static com.bioinceptionlabs.reactionblast.mapping.IMappingAlgorithm.MIXTURE;
import static com.bioinceptionlabs.reactionblast.mapping.IMappingAlgorithm.RINGS;

/**
 *
 * @contact Syed Asad Rahman, BioInception.
 * @author Syed Asad Rahman <info@bioinceptionlabs.com>
 *
 * @Copyright Syed Asad Rahman (C) 2004-2020
 */
public class CallableAtomMappingTool implements Serializable {

    static final String NEW_LINE = getProperty("line.separator");
    private final static ILoggingTool LOGGER
            = createLoggingTool(CallableAtomMappingTool.class);
    private static final long serialVersionUID = 0x29e2adb1716b13eL;
    /** Hard timeout per algorithm worker. Covers all MCS pairs + matrix selection. */
    private static final long ALGORITHM_TIMEOUT_MS = 120_000L; // 2 minutes
    private static final int MAPPING_PARALLELISM
            = Math.max(2, Math.min(3, Runtime.getRuntime().availableProcessors()));
    private static final ExecutorService MAPPING_EXECUTOR
            = Executors.newFixedThreadPool(MAPPING_PARALLELISM, new MappingThreadFactory());

    private Map<IMappingAlgorithm, Reactor> solution = null;

    /**
     * Takes a standardizer to standardize the reaction before mapping.
     *
     * @param reaction
     * @param standardizer
     * @param removeHydrogen
     * @param checkComplex will check complex mapping like ring systems
     * @throws Exception
     */
    public CallableAtomMappingTool(
            IReaction reaction,
            StandardizeReaction standardizer,
            boolean removeHydrogen,
            boolean checkComplex) throws Exception {
        solution = new EnumMap<>(IMappingAlgorithm.class);
        generateAtomAtomMapping(reaction, standardizer, removeHydrogen, checkComplex);
    }

    /**
     * Tries one strategy first on small reactions. A complete first map on
     * balanced inputs is compared with a bond-order-sensitive alternative.
     */
    private void generateAtomAtomMapping(
            IReaction reaction,
            StandardizeReaction standardizer,
            boolean removeHydrogen,
            boolean checkComplex) {
        if (Thread.currentThread().isInterrupted()) {
            return;
        }
        long mappingStart = currentTimeMillis();
        boolean balancedInput = isHeavyAtomBalanced(reaction);
        IReaction standardizedReaction = null;
        try {
            standardizedReaction = standardizer.standardize(reaction);
        } catch (InterruptedException e) {
            Thread.currentThread().interrupt();
            return;
        } catch (Exception e) {
            LOGGER.debug("ERROR: in AtomMappingTool standardization: " + e.getMessage());
            LOGGER.error(e);
        }
        if (standardizedReaction == null) {
            LOGGER.error("Failed to standardize reaction — cannot proceed with mapping");
            return;
        }

        MappingDiagnostics.resetReaction(standardizedReaction.getID());
        if (Thread.currentThread().isInterrupted()) {
            return;
        }

        if (isIdentityReaction(standardizedReaction)) {
            try {
                Reactor minResult = new MappingThread(
                        "IMappingAlgorithm.MIN", standardizedReaction, MIN, removeHydrogen).call();
                putSolution(MIN, minResult);
            } catch (InterruptedException e) {
                Thread.currentThread().interrupt();
            } catch (Exception e) {
                LOGGER.debug("MIN identity phase failed: " + e.getMessage());
                LOGGER.error(e);
            }
            return;
        }

        int totalMolecules = standardizedReaction.getReactantCount()
                + standardizedReaction.getProductCount();
        boolean hasRings = hasRingSystems(standardizedReaction);
        IMappingAlgorithm firstPass = (checkComplex && hasRings) ? RINGS : MIN;
        boolean maxOnly = false;
        if (totalMolecules <= 5) {
            java.util.concurrent.Future<Reactor> phase1Future = null;
            try {
                phase1Future = MAPPING_EXECUTOR.submit(new MappingThread(
                        "IMappingAlgorithm." + firstPass.name(),
                        standardizedReaction, firstPass, removeHydrogen, balancedInput));
                Reactor firstPassResult = phase1Future.get(
                        ALGORITHM_TIMEOUT_MS, java.util.concurrent.TimeUnit.MILLISECONDS);
                putSolution(firstPass, firstPassResult);

                if (firstPassResult != null && !firstPassResult.hasCompletedResidualMapping()
                        && isMappingAcceptable(firstPassResult.getReactionWithAtomAtomMapping())) {
                    if (!balancedInput) {
                        return;
                    }
                    maxOnly = true;
                }
            } catch (java.util.concurrent.TimeoutException e) {
                LOGGER.warn(firstPass + " phase timed out after " + ALGORITHM_TIMEOUT_MS + "ms");
                if (phase1Future != null) {
                    phase1Future.cancel(true);
                }
            } catch (InterruptedException e) {
                Thread.currentThread().interrupt();
                if (phase1Future != null) {
                    phase1Future.cancel(true);
                }
                return;
            } catch (Exception e) {
                LOGGER.debug(firstPass + " phase failed: " + e.getMessage());
                LOGGER.error(e);
            }
        }

        IMappingAlgorithm[] remaining;
        if (maxOnly) {
            remaining = new IMappingAlgorithm[]{MAX};
        } else if (solution.containsKey(MIN)) {
            remaining = new IMappingAlgorithm[]{MAX, MIXTURE, RINGS};
        } else if (solution.containsKey(RINGS)) {
            remaining = new IMappingAlgorithm[]{MIN, MAX, MIXTURE};
        } else {
            remaining = new IMappingAlgorithm[]{MIN, MAX, MIXTURE, RINGS};
        }

        java.util.List<java.util.concurrent.Future<Reactor>> submittedFutures = new java.util.ArrayList<>();
        try {
            CompletionService<Reactor> cs = new ExecutorCompletionService<>(MAPPING_EXECUTOR);
            int jobCounter = 0;
            for (IMappingAlgorithm algo : remaining) {
                if (Thread.currentThread().isInterrupted()) {
                    break;
                }
                LOGGER.debug("Submitting " + algo.description());
                submittedFutures.add(cs.submit(new MappingThread("IMappingAlgorithm." + algo.name(),
                        standardizedReaction, algo, removeHydrogen, balancedInput)));
                jobCounter++;
            }
            int collected = 0;
            for (int i = 0; i < jobCounter; i++) {
                try {
                    java.util.concurrent.Future<Reactor> future =
                            cs.poll(ALGORITHM_TIMEOUT_MS, java.util.concurrent.TimeUnit.MILLISECONDS);
                    if (future == null) {
                        LOGGER.warn("Algorithm poll timed out after " + ALGORITHM_TIMEOUT_MS
                                + "ms — " + (jobCounter - collected) + " remaining algorithms skipped");
                        break;
                    }
                    collected++;
                    Reactor chosen = future.get();
                    putSolution(chosen.getAlgorithm(), chosen);
                } catch (ExecutionException e) {
                    LOGGER.debug("Algorithm worker failed: " + e.getCause());
                    LOGGER.error(e);
                } catch (InterruptedException e) {
                    Thread.currentThread().interrupt();
                    LOGGER.debug("Mapping interrupted during collection: " + e.getMessage());
                    break;
                }
            }
            LOGGER.debug("======DONE CallableAtomMappingTool=======");
        } catch (Exception e) {
            LOGGER.debug("ERROR: in AtomMappingTool: " + e.getMessage());
            LOGGER.error(e);
        } finally {
            for (java.util.concurrent.Future<Reactor> f : submittedFutures) {
                if (!f.isDone()) {
                    f.cancel(true);
                }
            }
            if (standardizedReaction != null && standardizedReaction.getID() != null) {
                MappingDiagnostics.recordMappingPhase(
                        standardizedReaction.getID(),
                        currentTimeMillis() - mappingStart);
            }
            LOGGER.debug("!!!!Atom-Atom Mapping Done!!!!");
        }
    }

    /**
     * Accepts a non-identity reaction only when every heavy atom on both sides has a partner.
     */
    static boolean isMappingAcceptable(IReaction mapped) {
        return HeavyAtomMappingCoverage.measure(mapped).isComplete() && !isIdentityReaction(mapped);
    }

    /** Uses the input sides before reagent removal or other normalisation. */
    static boolean isHeavyAtomBalanced(IReaction reaction) {
        return reaction != null && countHeavyElements(reaction.getReactants())
                .equals(countHeavyElements(reaction.getProducts()));
    }

    private static Map<String, Integer> countHeavyElements(IAtomContainerSet molecules) {
        Map<String, Integer> counts = new HashMap<>();
        for (IAtomContainer molecule : molecules.atomContainers()) {
            for (IAtom atom : molecule.atoms()) {
                if (!"H".equals(atom.getSymbol())) {
                    counts.merge(atom.getSymbol(), 1, Integer::sum);
                }
            }
        }
        return counts;
    }

    /**
     * Check if a reaction is an identity/transporter (reactants ≡ products).
     *
     * Two criteria must both hold:
     * 1. Same molecule count on each side.
     * 2. The sorted list of stereo-canonical SMILES is identical — uses
     *    SmiFlavor.Stereo so that E/Z and R/S isomers are distinguished.
     *    A List (not a Set) is used so that stoichiometric multiplicity is
     *    preserved: "2 CC + CO → CC + 2 CO" is NOT identity even though the
     *    same SMILES strings appear on both sides.
     */
    private static boolean isIdentityReaction(IReaction reaction) {
        if (reaction.getReactantCount() != reaction.getProductCount()) {
            return false;
        }
        try {
            org.openscience.cdk.smiles.SmilesGenerator sg = new org.openscience.cdk.smiles.SmilesGenerator(
                    org.openscience.cdk.smiles.SmiFlavor.Canonical | org.openscience.cdk.smiles.SmiFlavor.Stereo);
            java.util.List<String> reactantSmiles = new java.util.ArrayList<>();
            java.util.List<String> productSmiles = new java.util.ArrayList<>();
            for (IAtomContainer ac : reaction.getReactants().atomContainers()) {
                reactantSmiles.add(sg.create(ac));
            }
            for (IAtomContainer ac : reaction.getProducts().atomContainers()) {
                productSmiles.add(sg.create(ac));
            }
            java.util.Collections.sort(reactantSmiles);
            java.util.Collections.sort(productSmiles);
            return reactantSmiles.equals(productSmiles);
        } catch (Exception e) {
            return false;
        }
    }

    private boolean hasRingSystems(IReaction reaction) {
        for (IAtomContainer ac : reaction.getReactants().atomContainers()) {
            if (hasRingSystems(ac)) {
                return true;
            }
        }
        for (IAtomContainer ac : reaction.getProducts().atomContainers()) {
            if (hasRingSystems(ac)) {
                return true;
            }
        }
        return false;
    }

    private boolean hasRingSystems(IAtomContainer container) {
        if (container == null || container.getAtomCount() < 3 || container.getBondCount() < 3) {
            return false;
        }
        for (IAtom atom : container.atoms()) {
            if (atom.isInRing() || atom.isAromatic()) {
                return true;
            }
        }
        try {
            return Cycles.sssr(container).numberOfCycles() > 0;
        } catch (Exception e) {
            return false;
        }
    }

    /**
     * @return the solution
     */
    public Map<IMappingAlgorithm, Reactor> getSolutions() {
        return unmodifiableMap(solution);
    }

    /**
     * @param solution the solution to set
     */
    private void putSolution(IMappingAlgorithm choice, Reactor reactor) {
        this.solution.put(choice, reactor);
    }

    /**
     * @author Syed Asad Rahman <info@bioinceptionlabs.com>
     */
    static class MappingThread implements java.util.concurrent.Callable<Reactor> {

        private static final ILoggingTool MT_LOGGER = createLoggingTool(MappingThread.class);

        private final IReaction cleanedReaction;
        private final IMappingAlgorithm algorithm;
        private final boolean removeHydrogen;
        private final boolean useCdkMcs;
        private final boolean refinePartners;

        MappingThread(String message, IReaction cleanedReaction,
                IMappingAlgorithm algorithm, boolean removeHydrogen) {
            this(message, cleanedReaction, algorithm, removeHydrogen, false, false);
        }

        MappingThread(String message, IReaction cleanedReaction,
                IMappingAlgorithm algorithm, boolean removeHydrogen, boolean useCdkMcs) {
            this(message, cleanedReaction, algorithm, removeHydrogen, useCdkMcs, true);
        }

        private MappingThread(String message, IReaction cleanedReaction,
                IMappingAlgorithm algorithm, boolean removeHydrogen, boolean useCdkMcs, boolean refinePartners) {
            this.cleanedReaction = cleanedReaction;
            this.algorithm = algorithm;
            this.removeHydrogen = removeHydrogen;
            this.useCdkMcs = useCdkMcs;
            this.refinePartners = refinePartners;
            MT_LOGGER.info("|++++++++++++++++++++++++++++|");
            MT_LOGGER.info("|Atom Atom Mapping Tool Initialized for " + message);
        }

        @Override
        public Reactor call() throws Exception {
            try {
                Reactor reactor;
                reactor = new Reactor(cleanedReaction, removeHydrogen, algorithm, useCdkMcs, refinePartners);
                MT_LOGGER.info("|Done " + reactor.getAlgorithm() + " |");
                return reactor;
            } catch (Exception ex) {
                throw ex;
            }
        }
    }

    private static final class MappingThreadFactory implements ThreadFactory {

        @Override
        public Thread newThread(Runnable runnable) {
            Thread thread = new Thread(runnable, "rdt-mapping");
            thread.setDaemon(true);
            return thread;
        }
    }

}
