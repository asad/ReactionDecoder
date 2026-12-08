/*
 * Copyright (c) 2018-2026. BioInception Labs Pvt. Ltd.
 */
package com.bioinceptionlabs.aamtool;

import java.io.BufferedReader;
import java.io.BufferedWriter;
import java.io.IOException;
import java.io.InputStreamReader;
import java.io.StringReader;
import java.net.URL;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Collections;
import java.util.EnumMap;
import java.util.HashMap;
import java.util.HashSet;
import java.util.Locale;
import java.util.List;
import java.util.Map;
import java.util.Objects;
import java.util.Set;
import java.util.TreeMap;
import java.util.stream.Collectors;

import org.junit.Test;
import org.junit.experimental.categories.Category;
import org.openscience.cdk.CDKConstants;
import org.openscience.cdk.Reaction;
import org.openscience.cdk.interfaces.IAtom;
import org.openscience.cdk.interfaces.IAtomContainer;
import org.openscience.cdk.interfaces.IAtomContainerSet;
import org.openscience.cdk.interfaces.IBond;
import org.openscience.cdk.interfaces.IReaction;
import com.bioinceptionlabs.reactionblast.mechanism.MappingSolution;
import com.bioinceptionlabs.reactionblast.mechanism.ReactionMechanismTool;
import com.bioinceptionlabs.reactionblast.mapping.MappingDiagnostics;
import com.bioinceptionlabs.reactionblast.mapping.MappingKeyUtil;
import com.bioinceptionlabs.reactionblast.tools.StandardizeReaction;
import com.bioinceptionlabs.reactionblast.tools.ChemicalFileIO.MDLRXNV2000Reader;
import com.bioinceptionlabs.testgroups.Benchmark;

import static org.junit.Assert.assertTrue;

/**
 * Golden Dataset Benchmark: 1,851 manually curated reactions from
 * Lin et al. "Atom-to-atom Mapping: A Benchmarking Study of Popular
 * Mapping Algorithms and Consensus Strategies"
 * Molecular Informatics 41(4):e2100138, 2022.
 * DOI: 10.1002/minf.202100138
 *
 * Compares atom correspondences and bond changes on the original structures,
 * both by input position and up to symmetry.
 *
 * @author Syed Asad Rahman
 */
@Category(Benchmark.class)
public class GoldenDatasetBenchmarkTest {

    private static final String GOLDEN_RDF = "benchmark/golden_dataset.rdf";
    private static final int MAX_REACTIONS = Integer.getInteger("golden.max", 0); // 0 = all
    private static final int SKIP_REACTIONS = Integer.getInteger("golden.skip", 0);
    private static final int REPORT_MISMATCHES = Integer.getInteger("golden.reportMismatches", 0);
    private static final int DUPLICATE_PROFILE_LIMIT = Integer.getInteger("golden.duplicate.max", 25);
    private static final int DUPLICATE_PROFILE_PRINT = Integer.getInteger("golden.duplicate.print", 10);
    private static final String BENCHMARK_ATOM_ID = "benchmarkAtomId";

    @Test
    public void benchmarkGoldenDataset() throws Exception {
        URL rdfUrl = getClass().getClassLoader().getResource(GOLDEN_RDF);
        if (rdfUrl == null) {
            System.out.println("SKIP: Golden dataset not found at " + GOLDEN_RDF);
            return;
        }

        String externalMappingsFile = System.getProperty("golden.externalMappings");
        Map<String, ExternalMapping> externalMappings = externalMappingsFile == null
                ? null : readExternalMappings(Path.of(externalMappingsFile));
        String resultsFile = System.getProperty("golden.results");
        String balanceFilter = System.getProperty("golden.balance", "all");
        HeavyAtomBalance cohort = switch (balanceFilter) {
            case "all" -> null;
            case "balanced" -> HeavyAtomBalance.BALANCED;
            case "unbalanced" -> HeavyAtomBalance.UNBALANCED;
            default -> throw new IllegalArgumentException("golden.balance must be all, balanced or unbalanced");
        };
        List<GoldReaction> goldReactions = parseRDF(rdfUrl);
        int start = Math.min(SKIP_REACTIONS, goldReactions.size());
        int limit = MAX_REACTIONS > 0 ? Math.min(start + MAX_REACTIONS, goldReactions.size())
                : goldReactions.size();
        System.out.println("Loaded " + goldReactions.size() + " reactions from golden dataset");

        List<CaseResult> results = new ArrayList<>();
        Map<HeavyAtomBalance, List<CaseResult>> balanceCohorts = new EnumMap<>(HeavyAtomBalance.class);
        LegacyDiagnostics diagnostics = new LegacyDiagnostics();
        int mismatchReports = 0;
        long startTime = System.nanoTime();
        try (BufferedWriter writer = resultsFile == null ? null : Files.newBufferedWriter(Path.of(resultsFile))) {
            if (writer != null) {
                writer.write("case_id\tstatus\tatom_pairs\treference_atoms\tcovered_reference_atoms"
                        + "\tmatched_reference_atoms\treference_changes\tpredicted_changes\tatom_exact"
                        + "\tmolecule_exact\tbond_changes_exact\treaction_centre_exact\tdetail"
                        + "\tatom_symmetry_equivalent\tbond_changes_symmetry_equivalent\tcomplete_map"
                        + "\theavy_atom_balanced\n");
            }
            for (int i = start; i < limit; i++) {
                String caseId = "GOLDEN_" + (i + 1);
                GoldReaction gold = goldReactions.get(i);
                IReaction original = parseRXNBlock(gold.rxnBlock);
                HeavyAtomBalance balance = original == null ? HeavyAtomBalance.UNKNOWN
                        : isHeavyAtomBalanced(original) ? HeavyAtomBalance.BALANCED : HeavyAtomBalance.UNBALANCED;
                if (cohort != null && balance != cohort) {
                    continue;
                }
                CaseResult result = scoreCase(caseId, gold, original, externalMappings, diagnostics);
                results.add(result);
                balanceCohorts.computeIfAbsent(balance, key -> new ArrayList<>()).add(result);
                if (writer != null) {
                    writer.write(result.toTsv() + "\t" + balance.tsvValue);
                    writer.newLine();
                    if (results.size() % 50 == 0) {
                        writer.flush();
                    }
                }
                if (mismatchReports < REPORT_MISMATCHES
                        && (!result.atomExact() || !result.bondChangesExact())) {
                    mismatchReports++;
                    System.out.printf("  %s %s (atom exact=%s, bond changes exact=%s)%n",
                            caseId, result.status(), result.atomExact(), result.bondChangesExact());
                    System.out.println("    predicted changes=" + result.predictedChanges());
                    System.out.println("    reference changes=" + result.referenceChanges());
                }
                if (cohort != null) {
                    if (results.size() % 100 == 0) {
                        System.out.printf("  Progress: %d %s reactions scored%n", results.size(), balanceFilter);
                    }
                } else if (results.size() % 100 == 0 || i + 1 == limit) {
                    System.out.printf("  Progress: %d/%d%n", results.size(), limit - start);
                }
            }
        }

        int total = results.size();
        int successful = (int) results.stream().filter(result -> result.status().equals("mapped")).count();
        int referenceAtoms = results.stream().mapToInt(CaseResult::referenceAtoms).sum();
        int coveredAtoms = results.stream().mapToInt(CaseResult::coveredReferenceAtoms).sum();
        int matchedAtoms = results.stream().mapToInt(CaseResult::matchedReferenceAtoms).sum();
        Map<String, Integer> outcomes = new TreeMap<>();
        results.forEach(result -> outcomes.merge(result.status(), 1, Integer::sum));

        System.out.println("=== Lin golden dataset results ===");
        System.out.println("Total reactions: " + total);
        System.out.println("Outcomes: " + outcomes);
        printMetric("Mapping success", successful, total);
        printMetric("Exact atom mapping", results.stream().filter(CaseResult::atomExact).count(), total);
        printMetric("Symmetry-aware whole-map agreement",
                results.stream().filter(result -> result.symmetry().atomMapping()).count(), total);
        printMetric("Exact molecule correspondence", results.stream().filter(CaseResult::moleculeExact).count(), total);
        printMetric("Exact bond-change agreement", results.stream().filter(CaseResult::bondChangesExact).count(), total);
        printMetric("Symmetry-aware bond-change agreement",
                results.stream().filter(result -> result.symmetry().bondChanges()).count(), total);
        printMetric("Exact reaction-centre agreement", results.stream().filter(CaseResult::reactionCentreExact).count(), total);
        printMetric("Reference atom coverage", coveredAtoms, referenceAtoms);
        printMetric("Reference atom matches", matchedAtoms, referenceAtoms);
        List<CaseResult> complete = results.stream().filter(CaseResult::completeMap).toList();
        int completeCount = complete.size();
        printMetric("Complete maps", completeCount, total);
        printMetric("Exact atom mapping on complete maps",
                complete.stream().filter(CaseResult::atomExact).count(), completeCount);
        printMetric("Exact bond-change agreement on complete maps",
                complete.stream().filter(CaseResult::bondChangesExact).count(), completeCount);
        printMetric("Symmetry-aware whole-map agreement on complete maps",
                complete.stream().filter(result -> result.symmetry().atomMapping()).count(), completeCount);
        printMetric("Symmetry-aware bond-change agreement on complete maps",
                complete.stream().filter(result -> result.symmetry().bondChanges()).count(), completeCount);
        balanceCohorts.forEach(GoldenDatasetBenchmarkTest::printBalanceCohort);
        System.out.printf(Locale.ROOT, "Elapsed: %.3f s%n", (System.nanoTime() - startTime) / 1_000_000_000.0);
        if (externalMappings == null) {
            System.out.println("Algorithms per reaction: " + formatDistribution(diagnostics.algorithmsPerReaction));
            System.out.println("Selected algorithms: " + formatDistribution(diagnostics.selectedAlgorithms));
            System.out.printf(Locale.ROOT, "CDK MCS results accepted: %d of %d searches%n",
                    diagnostics.cdkMcsResults, diagnostics.cdkMcsSearches);
            if (total > 0) {
                System.out.printf(Locale.ROOT, "Average mapping phase: %.1f ms%n",
                        (double) diagnostics.mappingPhaseMs / total);
                System.out.printf(Locale.ROOT, "Average evaluation phase: %.1f ms%n",
                        (double) diagnostics.evaluationPhaseMs / total);
            }
            assertTrue("Mapping success rate should be > 70%", successful > total * 0.70);
        }
    }

    private CaseResult scoreCase(String caseId, GoldReaction gold, IReaction original,
            Map<String, ExternalMapping> externalMappings, LegacyDiagnostics diagnostics)
            throws CloneNotSupportedException {
        if (original == null) {
            return CaseResult.failed(caseId, "parse-error", 0, "Could not parse the reference reaction");
        }
        assignBenchmarkAtomIds(original);
        Map<String, IAtom> reactants = atomsById(original.getReactants());
        Map<String, IAtom> products = atomsById(original.getProducts());
        Map<String, String> referenceMap;
        try {
            referenceMap = extractMapByBenchmarkId(original);
        } catch (IllegalArgumentException e) {
            return CaseResult.failed(caseId, "reference-error", 0, e.getMessage());
        }
        if (!isValidMapping(reactants, products, referenceMap)) {
            return CaseResult.failed(caseId, "reference-error", referenceMap.size(), "Invalid reference atom mapping");
        }

        Map<String, String> prediction;
        try {
            if (externalMappings != null) {
                ExternalMapping candidate = externalMappings.get(caseId);
                if (candidate == null) {
                    return CaseResult.failed(caseId, "missing-external", referenceMap.size(), "");
                }
                if (!candidate.status().equals("mapped")) {
                    return CaseResult.failed(caseId, candidate.status(), referenceMap.size(), "");
                }
                prediction = candidate.atomPairs();
            } else {
                IReaction input = parseRXNBlock(gold.rxnBlock);
                if (input == null) {
                    return CaseResult.failed(caseId, "parse-error", referenceMap.size(), "Could not parse the mapper input");
                }
                assignBenchmarkAtomIds(input);
                stripAtomMaps(input);
                ReactionMechanismTool mapper = performAtomAtomMapping(input, caseId);
                MappingSolution solution = mapper.getSelectedSolution();
                diagnostics.record(caseId, solution);
                if (solution == null || solution.getReaction() == null) {
                    return CaseResult.failed(caseId, "no-map", referenceMap.size(), "");
                }
                prediction = extractMapByBenchmarkId(solution.getReaction());
            }
            if (prediction.isEmpty()) {
                return CaseResult.failed(caseId, "no-map", referenceMap.size(), "");
            }
            if (!isValidMapping(reactants, products, prediction)) {
                return CaseResult.failed(caseId, "invalid-map", referenceMap.size(), "Invalid candidate atom mapping");
            }
        } catch (IllegalArgumentException e) {
            return CaseResult.failed(caseId, "invalid-map", referenceMap.size(), e.getMessage());
        } catch (Exception e) {
            return CaseResult.failed(caseId, "error", referenceMap.size(), e.getClass().getSimpleName());
        }

        int covered = 0;
        int matched = 0;
        for (Map.Entry<String, String> pair : referenceMap.entrySet()) {
            String target = prediction.get(pair.getKey());
            if (target != null) {
                covered++;
                if (target.equals(pair.getValue())) {
                    matched++;
                }
            }
        }
        Set<BondChange> referenceChanges = extractBondChanges(original, referenceMap);
        Set<BondChange> predictedChanges = extractBondChanges(original, prediction);
        GoldenSymmetryScorer.Result symmetry = GoldenSymmetryScorer.compare(
                original, referenceMap, prediction, referenceChanges, predictedChanges);
        return new CaseResult(caseId, "mapped", prediction, referenceMap.size(), covered, matched,
                referenceChanges, predictedChanges, prediction.equals(referenceMap),
                extractMolMapPairs(prediction).equals(extractMolMapPairs(referenceMap)),
                predictedChanges.equals(referenceChanges),
                reactionCentre(predictedChanges).equals(reactionCentre(referenceChanges)), "", symmetry,
                isCompleteMapping(reactants, products, prediction));
    }

    private static void printMetric(String metric, long numerator, int denominator) {
        double percentage = denominator == 0 ? 0 : 100.0 * numerator / denominator;
        System.out.printf(Locale.ROOT, "%s: %d/%d (%.1f%%)%n", metric, numerator, denominator, percentage);
    }

    private static void printBalanceCohort(HeavyAtomBalance balance, List<CaseResult> cohort) {
        System.out.printf("Heavy-atom balanced = %s (%d reactions)%n", balance.tsvValue, cohort.size());
        printMetric("  Mapping success", cohort.stream().filter(result -> result.status().equals("mapped")).count(),
                cohort.size());
        printMetric("  Symmetry-aware whole-map agreement",
                cohort.stream().filter(result -> result.symmetry().atomMapping()).count(), cohort.size());
        printMetric("  Symmetry-aware bond-change agreement",
                cohort.stream().filter(result -> result.symmetry().bondChanges()).count(), cohort.size());
    }

    static boolean isHeavyAtomBalanced(IReaction reaction) {
        return countHeavyAtoms(reaction.getReactants()).equals(countHeavyAtoms(reaction.getProducts()));
    }

    private static Map<String, Integer> countHeavyAtoms(IAtomContainerSet molecules) {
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

    private static Map<String, ExternalMapping> readExternalMappings(Path path) throws IOException {
        Map<String, ExternalMapping> results = new HashMap<>();
        Set<String> statuses = Set.of("mapped", "no-map", "error", "invalid-map");
        try (BufferedReader reader = Files.newBufferedReader(path)) {
            if (!"case_id\tstatus\tatom_pairs".equals(reader.readLine())) {
                throw new IOException("Expected TSV columns case_id, status and atom_pairs");
            }
            String line;
            int lineNumber = 1;
            while ((line = reader.readLine()) != null) {
                lineNumber++;
                String[] columns = line.split("\t", -1);
                if (columns.length != 3 || !columns[0].matches("GOLDEN_[1-9][0-9]*")
                        || !statuses.contains(columns[1])
                        || columns[1].equals("mapped") == columns[2].isEmpty()) {
                    throw new IOException("Invalid external mapping at TSV line " + lineNumber);
                }
                Map<String, String> atomPairs = new HashMap<>();
                if (!columns[2].isEmpty()) {
                    for (String pair : columns[2].split(";", -1)) {
                        String[] atoms = pair.split("=", -1);
                        if (atoms.length != 2 || !atoms[0].matches("R:[0-9]+:[0-9]+")
                                || !atoms[1].matches("P:[0-9]+:[0-9]+")
                                || atomPairs.putIfAbsent(atoms[0], atoms[1]) != null) {
                            throw new IOException("Invalid atom pair at TSV line " + lineNumber);
                        }
                    }
                }
                if (results.putIfAbsent(columns[0], new ExternalMapping(columns[1], atomPairs)) != null) {
                    throw new IOException("Duplicate case at TSV line " + lineNumber);
                }
            }
        }
        return results;
    }

    private record ExternalMapping(String status, Map<String, String> atomPairs) {
    }

    private enum HeavyAtomBalance {
        BALANCED("true"), UNBALANCED("false"), UNKNOWN("unknown");

        private final String tsvValue;

        HeavyAtomBalance(String tsvValue) {
            this.tsvValue = tsvValue;
        }
    }

    private record CaseResult(String caseId, String status, Map<String, String> atomPairs, int referenceAtoms,
            int coveredReferenceAtoms, int matchedReferenceAtoms, Set<BondChange> referenceChanges,
            Set<BondChange> predictedChanges, boolean atomExact, boolean moleculeExact,
            boolean bondChangesExact, boolean reactionCentreExact, String detail, GoldenSymmetryScorer.Result symmetry,
            boolean completeMap) {

        private static CaseResult failed(String caseId, String status, int referenceAtoms, String detail) {
            return new CaseResult(caseId, status, Map.of(), referenceAtoms, 0, 0, Set.of(), Set.of(),
                    false, false, false, false, detail, new GoldenSymmetryScorer.Result(false, false), false);
        }

        private String toTsv() {
            String pairs = new TreeMap<>(atomPairs).entrySet().stream()
                    .map(pair -> pair.getKey() + "=" + pair.getValue()).collect(Collectors.joining(";"));
            return String.join("\t", caseId, status, pairs, Integer.toString(referenceAtoms),
                    Integer.toString(coveredReferenceAtoms), Integer.toString(matchedReferenceAtoms),
                    status.equals("mapped") ? Integer.toString(referenceChanges.size()) : "",
                    status.equals("mapped") ? Integer.toString(predictedChanges.size()) : "",
                    Boolean.toString(atomExact), Boolean.toString(moleculeExact),
                    Boolean.toString(bondChangesExact), Boolean.toString(reactionCentreExact),
                    detail == null ? "" : detail.replaceAll("[\\t\\r\\n]", " "),
                    Boolean.toString(symmetry.atomMapping()), Boolean.toString(symmetry.bondChanges()),
                    Boolean.toString(completeMap));
        }
    }

    private static final class LegacyDiagnostics {
        private final Map<Integer, Integer> algorithmsPerReaction = new HashMap<>();
        private final Map<String, Integer> selectedAlgorithms = new HashMap<>();
        private long mappingPhaseMs;
        private long evaluationPhaseMs;
        private long cdkMcsSearches;
        private long cdkMcsResults;

        private void record(String caseId, MappingSolution solution) {
            MappingDiagnostics.ReactionSnapshot snapshot = MappingDiagnostics.snapshot(caseId);
            algorithmsPerReaction.merge(snapshot.algorithms.size(), 1, Integer::sum);
            mappingPhaseMs += snapshot.mappingPhaseMillis;
            evaluationPhaseMs += snapshot.evaluationPhaseMillis;
            cdkMcsSearches += snapshot.cdkMcsSearches;
            cdkMcsResults += snapshot.cdkMcsResults;
            if (solution != null) {
                selectedAlgorithms.merge(solution.getAlgorithmID().name(), 1, Integer::sum);
            }
        }
    }

    @Test
    public void profileDuplicateStoichiometrySubset() throws Exception {
        URL rdfUrl = getClass().getClassLoader().getResource(GOLDEN_RDF);
        if (rdfUrl == null) {
            System.out.println("SKIP: Golden dataset not found at " + GOLDEN_RDF);
            return;
        }

        List<GoldReaction> goldReactions = parseRDF(rdfUrl);
        List<Integer> selected = new ArrayList<>();
        for (int i = 0; i < goldReactions.size() && selected.size() < DUPLICATE_PROFILE_LIMIT; i++) {
            IReaction rxn = parseRXNBlock(goldReactions.get(i).rxnBlock);
            if (rxn == null) {
                continue;
            }
            assignBenchmarkAtomIds(rxn);
            IReaction standardized = new StandardizeReaction().standardize(rxn);
            if (hasDuplicateStructures(standardized)) {
                selected.add(i);
            }
        }

        System.out.println("Loaded " + goldReactions.size() + " reactions from golden dataset");
        System.out.println("Duplicate-stoichiometry benchmark subset: " + selected.size() + " reactions");
        assertTrue("Expected at least one duplicate-stoichiometry reaction", !selected.isEmpty());

        long totalCandidatePairs = 0;
        long totalUniquePairs = 0;
        long totalScheduledJobs = 0;
        long totalActualMcsSearches = 0;
        long totalSubstructureSearches = 0;
        long totalCacheHits = 0;
        long totalQuickCalls = 0;
        long totalQuickCacheHits = 0;
        long totalQuickSearches = 0;
        long totalElapsedMs = 0;
        long totalMatcherInvocations = 0;
        long firstInvocationMcsSearches = 0;
        long followUpMcsSearches = 0;
        long firstInvocationUniquePairs = 0;
        long followUpUniquePairs = 0;

        int printed = 0;
        for (int index : selected) {
            String reactionId = "GOLDEN_DUP_" + (index + 1);
            IReaction rdtRxn = parseRXNBlock(goldReactions.get(index).rxnBlock);
            if (rdtRxn == null) {
                continue;
            }
            assignBenchmarkAtomIds(rdtRxn);
            stripAtomMaps(rdtRxn);

            long start = System.currentTimeMillis();
            performAtomAtomMapping(rdtRxn, reactionId);
            long elapsed = System.currentTimeMillis() - start;
            MappingDiagnostics.ReactionSnapshot snapshot = MappingDiagnostics.snapshot(reactionId);

            long reactionCandidatePairs = 0;
            long reactionUniquePairs = 0;
            long reactionScheduledJobs = 0;
            long reactionActualMcsSearches = 0;
            long reactionSubstructureSearches = 0;
            long reactionCacheHits = 0;
            long reactionQuickCalls = 0;
            long reactionQuickCacheHits = 0;
            long reactionQuickSearches = 0;
            long reactionMatcherInvocations = 0;
            List<String> algorithms = new ArrayList<>();

            for (MappingDiagnostics.AlgorithmSnapshot algorithmSnapshot : snapshot.algorithms) {
                algorithms.add(algorithmSnapshot.algorithm);
                reactionQuickCalls += algorithmSnapshot.quickMappingCalls;
                reactionQuickCacheHits += algorithmSnapshot.quickMappingCacheHits;
                reactionQuickSearches += algorithmSnapshot.quickMappingSearches;
                for (MappingDiagnostics.MatcherInvocationSnapshot invocation : algorithmSnapshot.invocations) {
                    reactionMatcherInvocations++;
                    reactionCandidatePairs += invocation.candidatePairs;
                    reactionUniquePairs += invocation.uniquePairs;
                    reactionScheduledJobs += invocation.scheduledJobs;
                    reactionActualMcsSearches += invocation.actualMcsSearches;
                    reactionSubstructureSearches += invocation.substructureSearches;
                    reactionCacheHits += invocation.cacheHits;
                    if (invocation.invocationIndex == 1) {
                        firstInvocationMcsSearches += invocation.actualMcsSearches;
                        firstInvocationUniquePairs += invocation.uniquePairs;
                    } else {
                        followUpMcsSearches += invocation.actualMcsSearches;
                        followUpUniquePairs += invocation.uniquePairs;
                    }
                }
            }

            totalCandidatePairs += reactionCandidatePairs;
            totalUniquePairs += reactionUniquePairs;
            totalScheduledJobs += reactionScheduledJobs;
            totalActualMcsSearches += reactionActualMcsSearches;
            totalSubstructureSearches += reactionSubstructureSearches;
            totalCacheHits += reactionCacheHits;
            totalQuickCalls += reactionQuickCalls;
            totalQuickCacheHits += reactionQuickCacheHits;
            totalQuickSearches += reactionQuickSearches;
            totalElapsedMs += elapsed;
            totalMatcherInvocations += reactionMatcherInvocations;

            if (printed < DUPLICATE_PROFILE_PRINT) {
                int duplicateMultiplicity = maxDuplicateMultiplicity(parseRXNBlock(goldReactions.get(index).rxnBlock));
                System.out.printf(
                        "  %s dup-max=%d algos=%s matcher=%d pairs=%d unique=%d scheduled=%d mcs=%d sub=%d cache=%d quick=%d/%d time=%dms%n",
                        reactionId,
                        duplicateMultiplicity,
                        algorithms,
                        reactionMatcherInvocations,
                        reactionCandidatePairs,
                        reactionUniquePairs,
                        reactionScheduledJobs,
                        reactionActualMcsSearches,
                        reactionSubstructureSearches,
                        reactionCacheHits,
                        reactionQuickCacheHits,
                        reactionQuickCalls,
                        elapsed);
                printed++;
            }
        }

        double uniqueReductionPct = totalCandidatePairs == 0 ? 0.0
                : 100.0 * (totalCandidatePairs - totalUniquePairs) / totalCandidatePairs;
        double followUpMcsPct = totalActualMcsSearches == 0 ? 0.0
                : 100.0 * followUpMcsSearches / totalActualMcsSearches;

        System.out.println();
        System.out.println("=== Duplicate Stoichiometry Diagnostics ===");
        System.out.println("Reactions profiled:      " + selected.size());
        System.out.println("Total candidate pairs:   " + totalCandidatePairs);
        System.out.println("Unique structural pairs: " + totalUniquePairs);
        System.out.println("Pair reduction:          " + String.format("%.1f%%", uniqueReductionPct));
        System.out.println("Matcher invocations:     " + totalMatcherInvocations);
        System.out.println("Scheduled MCS jobs:      " + totalScheduledJobs);
        System.out.println("Actual MCS searches:     " + totalActualMcsSearches);
        System.out.println("Substructure searches:   " + totalSubstructureSearches);
        System.out.println("MCS cache hits:          " + totalCacheHits);
        System.out.println("QuickMapping calls:      " + totalQuickCalls);
        System.out.println("QuickMapping cache hits: " + totalQuickCacheHits);
        System.out.println("QuickMapping searches:   " + totalQuickSearches);
        System.out.println("Elapsed time:            " + totalElapsedMs + " ms");
        System.out.println("First-pass unique pairs: " + firstInvocationUniquePairs);
        System.out.println("Follow-up unique pairs:  " + followUpUniquePairs);
        System.out.println("First-pass MCS calls:    " + firstInvocationMcsSearches);
        System.out.println("Follow-up MCS calls:     " + followUpMcsSearches);
        System.out.println("Follow-up MCS share:     " + String.format("%.1f%%", followUpMcsPct));
        System.out.println("Fragment-stage hotspot:  "
                + (followUpMcsPct >= 50.0 ? "likely" : "not dominant in this subset"));
    }

    /** Scores bonds on the original structures. Bonds with an unmapped endpoint are excluded. */
    static Set<BondChange> extractBondChanges(IReaction original, Map<String, String> atomMap) {
        Map<String, String> productToReactant = new HashMap<>();
        Map<String, String> reactantIds = new HashMap<>();
        atomMap.forEach((reactant, product) -> {
            productToReactant.put(product, reactant);
            reactantIds.put(reactant, reactant);
        });
        Map<AtomPair, String> reactantBonds = collectBonds(original.getReactants(), reactantIds);
        Map<AtomPair, String> productBonds = collectBonds(original.getProducts(), productToReactant);
        Set<AtomPair> pairs = new HashSet<>(reactantBonds.keySet());
        pairs.addAll(productBonds.keySet());
        Set<BondChange> changes = new HashSet<>();
        for (AtomPair pair : pairs) {
            String before = reactantBonds.get(pair);
            String after = productBonds.get(pair);
            if (!Objects.equals(before, after)) {
                changes.add(new BondChange(pair, before, after));
            }
        }
        return changes;
    }

    private static Map<AtomPair, String> collectBonds(IAtomContainerSet molecules, Map<String, String> projectedIds) {
        Map<AtomPair, String> bonds = new HashMap<>();
        for (IAtomContainer molecule : molecules.atomContainers()) {
            for (IBond bond : molecule.bonds()) {
                String first = projectedIds.get(getBenchmarkAtomId(bond.getBegin()));
                String second = projectedIds.get(getBenchmarkAtomId(bond.getEnd()));
                if (first != null && second != null) {
                    AtomPair pair = first.compareTo(second) < 0
                            ? new AtomPair(first, second) : new AtomPair(second, first);
                    bonds.put(pair, bond.isAromatic() ? "AROMATIC" : String.valueOf(bond.getOrder()));
                }
            }
        }
        return bonds;
    }

    private static Set<String> reactionCentre(Set<BondChange> changes) {
        Set<String> atoms = new HashSet<>();
        for (BondChange change : changes) {
            atoms.add(change.atoms().first());
            atoms.add(change.atoms().second());
        }
        return atoms;
    }

    record AtomPair(String first, String second) {
    }

    record BondChange(AtomPair atoms, String before, String after) {
        @Override
        public String toString() {
            String type = before == null ? "FORM" : after == null ? "BREAK" : "ORDER";
            return type + ":" + atoms.first() + "-" + atoms.second() + ":" + before + ">" + after;
        }
    }

    private static boolean isValidMapping(Map<String, IAtom> reactants, Map<String, IAtom> products,
            Map<String, String> atomMap) {
        if (atomMap.isEmpty() || new HashSet<>(atomMap.values()).size() != atomMap.size()) {
            return false;
        }
        for (Map.Entry<String, String> pair : atomMap.entrySet()) {
            IAtom reactant = reactants.get(pair.getKey());
            IAtom product = products.get(pair.getValue());
            if (reactant == null || product == null
                    || !Objects.equals(reactant.getAtomicNumber(), product.getAtomicNumber())) {
                return false;
            }
        }
        return true;
    }

    /** Checks whether a validated map covers both sides and preserves the mapped isotopes. */
    static boolean isCompleteMapping(Map<String, IAtom> reactants, Map<String, IAtom> products,
            Map<String, String> atomMap) {
        return coversAllNonHydrogen(reactants, atomMap.keySet())
                && coversAllNonHydrogen(products, new HashSet<>(atomMap.values()))
                && atomMap.entrySet().stream().allMatch(pair -> Objects.equals(
                        reactants.get(pair.getKey()).getMassNumber(),
                        products.get(pair.getValue()).getMassNumber()));
    }

    private static boolean coversAllNonHydrogen(Map<String, IAtom> atoms, Set<String> mappedIds) {
        return atoms.entrySet().stream().allMatch(entry ->
                Objects.equals(entry.getValue().getAtomicNumber(), 1) || mappedIds.contains(entry.getKey()));
    }

    static Map<String, IAtom> atomsById(IAtomContainerSet molecules) {
        Map<String, IAtom> atoms = new HashMap<>();
        for (IAtomContainer molecule : molecules.atomContainers()) {
            for (IAtom atom : molecule.atoms()) {
                atoms.put(getBenchmarkAtomId(atom), atom);
            }
        }
        return atoms;
    }

    private Set<String> extractMolMapPairs(Map<String, String> atomMapByAtomId) {
        Set<String> molPairs = new HashSet<>();
        for (Map.Entry<String, String> entry : atomMapByAtomId.entrySet()) {
            Integer reactantMol = extractMoleculeIndex(entry.getKey());
            Integer productMol = extractMoleculeIndex(entry.getValue());
            if (reactantMol != null && productMol != null) {
                molPairs.add("R:" + reactantMol + ">P:" + productMol);
            }
        }
        return molPairs;
    }

    private Integer extractMoleculeIndex(String atomId) {
        if (atomId == null) {
            return null;
        }
        String[] parts = atomId.split(":");
        if (parts.length != 3) {
            return null;
        }
        try {
            return Integer.parseInt(parts[1]);
        } catch (NumberFormatException e) {
            return null;
        }
    }

    static Map<String, String> extractMapByBenchmarkId(IReaction reaction) {
        Map<Integer, String> reactants = occurrenceIdsByMapNumber(reaction.getReactants());
        Map<Integer, String> products = occurrenceIdsByMapNumber(reaction.getProducts());
        Map<String, String> pairs = new HashMap<>();
        reactants.forEach((number, reactantId) -> {
            String productId = products.get(number);
            if (productId != null && pairs.putIfAbsent(reactantId, productId) != null) {
                throw new IllegalArgumentException("An atom occurrence appears in more than one map pair");
            }
        });
        return pairs;
    }

    private static Map<Integer, String> occurrenceIdsByMapNumber(IAtomContainerSet molecules) {
        Map<Integer, String> occurrences = new HashMap<>();
        for (IAtomContainer molecule : molecules.atomContainers()) {
            for (IAtom atom : molecule.atoms()) {
                int number = getAtomMapNumber(atom);
                String atomId = getBenchmarkAtomId(atom);
                if (number > 0 && atomId != null && occurrences.putIfAbsent(number, atomId) != null) {
                    throw new IllegalArgumentException("An atom map number appears twice on one side");
                }
            }
        }
        return occurrences;
    }

    static void assignBenchmarkAtomIds(IReaction rxn) {
        int molIndex = 0;
        for (IAtomContainer mol : rxn.getReactants().atomContainers()) {
            for (int atomIndex = 0; atomIndex < mol.getAtomCount(); atomIndex++) {
                mol.getAtom(atomIndex).setProperty(BENCHMARK_ATOM_ID, "R:" + molIndex + ":" + atomIndex);
            }
            molIndex++;
        }
        molIndex = 0;
        for (IAtomContainer mol : rxn.getProducts().atomContainers()) {
            for (int atomIndex = 0; atomIndex < mol.getAtomCount(); atomIndex++) {
                mol.getAtom(atomIndex).setProperty(BENCHMARK_ATOM_ID, "P:" + molIndex + ":" + atomIndex);
            }
            molIndex++;
        }
    }

    static String getBenchmarkAtomId(IAtom atom) {
        Object atomId = atom.getProperty(BENCHMARK_ATOM_ID);
        return atomId != null ? atomId.toString() : null;
    }

    private static int getAtomMapNumber(IAtom atom) {
        int mapIdx = atom.getMapIdx();
        if (mapIdx > 0) return mapIdx;
        Object prop = atom.getProperty("molAtomMapNumber");
        if (prop instanceof Integer && (Integer) prop > 0) return (Integer) prop;
        prop = atom.getProperty("ATOM_ATOM_MAPPING");
        if (prop instanceof Integer && (Integer) prop > 0) return (Integer) prop;
        if (prop instanceof String) {
            try { return Integer.parseInt((String) prop); } catch (NumberFormatException e) { /* skip */ }
        }
        return 0;
    }

    // ---- RDF parsing ----

    private List<GoldReaction> parseRDF(URL rdfUrl) throws IOException {
        List<GoldReaction> reactions = new ArrayList<>();
        try (BufferedReader br = new BufferedReader(new InputStreamReader(rdfUrl.openStream()))) {
            String line;
            StringBuilder rxnBlock = null;
            boolean inReaction = false;
            while ((line = br.readLine()) != null) {
                if (line.startsWith("$RFMT")) {
                    if (rxnBlock != null && rxnBlock.length() > 0) {
                        reactions.add(new GoldReaction(rxnBlock.toString()));
                    }
                    rxnBlock = new StringBuilder();
                    inReaction = true;
                    continue;
                }
                if (inReaction && rxnBlock != null) {
                    if (line.startsWith("$DTYPE") || line.startsWith("$DATUM")) continue;
                    rxnBlock.append(line).append("\n");
                }
            }
            if (rxnBlock != null && rxnBlock.length() > 0) {
                reactions.add(new GoldReaction(rxnBlock.toString()));
            }
        }
        return reactions;
    }

    private IReaction parseRXNBlock(String rxnBlock) {
        try {
            MDLRXNV2000Reader reader = new MDLRXNV2000Reader(
                    new BufferedReader(new StringReader(rxnBlock)));
            return reader.read(new Reaction());
        } catch (Exception e) {
            return null;
        }
    }

    private void stripAtomMaps(IReaction rxn) {
        for (int mappingIndex = rxn.getMappingCount() - 1; mappingIndex >= 0; mappingIndex--) {
            rxn.removeMapping(mappingIndex);
        }
        rxn.setFlag(CDKConstants.MAPPED, false);
        for (IAtomContainer mol : rxn.getReactants().atomContainers()) {
            for (IAtom atom : mol.atoms()) {
                atom.removeProperty("molAtomMapNumber");
                atom.removeProperty("ATOM_ATOM_MAPPING");
                atom.setMapIdx(0);
            }
        }
        for (IAtomContainer mol : rxn.getProducts().atomContainers()) {
            for (IAtom atom : mol.atoms()) {
                atom.removeProperty("molAtomMapNumber");
                atom.removeProperty("ATOM_ATOM_MAPPING");
                atom.setMapIdx(0);
            }
        }
    }

    private ReactionMechanismTool performAtomAtomMapping(IReaction rxn, String id) throws Exception {
        rxn.setID(id);
        return new ReactionMechanismTool(rxn, true, true, false, true, true,
                new StandardizeReaction());
    }

    private boolean hasDuplicateStructures(IReaction reaction) {
        return maxDuplicateMultiplicity(reaction) > 1;
    }

    private int maxDuplicateMultiplicity(IReaction reaction) {
        if (reaction == null) {
            return 0;
        }
        int max = 1;
        max = Math.max(max, maxDuplicateMultiplicity(reaction.getReactants()));
        max = Math.max(max, maxDuplicateMultiplicity(reaction.getProducts()));
        return max;
    }

    private int maxDuplicateMultiplicity(org.openscience.cdk.interfaces.IAtomContainerSet containers) {
        Map<String, Integer> counts = new HashMap<>();
        int max = 1;
        for (IAtomContainer container : containers.atomContainers()) {
            String key = MappingKeyUtil.computeStructureKey(container);
            int count = counts.merge(key, 1, Integer::sum);
            if (count > max) {
                max = count;
            }
        }
        return max;
    }

    private String formatDistribution(Map<?, Integer> distribution) {
        List<String> entries = new ArrayList<>();
        for (Map.Entry<?, Integer> entry : distribution.entrySet()) {
            entries.add(entry.getKey() + "=" + entry.getValue());
        }
        Collections.sort(entries);
        return entries.toString();
    }

    private static class GoldReaction {
        final String rxnBlock;
        GoldReaction(String rxnBlock) { this.rxnBlock = rxnBlock; }
    }
}
