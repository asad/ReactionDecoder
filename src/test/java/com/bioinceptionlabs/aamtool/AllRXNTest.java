/*
 * Copyright (c) 2018-2026. BioInception Labs Pvt. Ltd.
 */
package com.bioinceptionlabs.aamtool;

import com.bioinceptionlabs.reactionblast.mechanism.ReactionMechanismTool;
import com.bioinceptionlabs.reactionblast.tools.MappingUtility;
import com.bioinceptionlabs.testgroups.FullRegression;
import java.net.URL;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import org.junit.Test;
import org.junit.experimental.categories.Category;

import static com.bioinceptionlabs.reactionblast.tools.TestUtility.BRENDA_RXN_DIR;
import static com.bioinceptionlabs.reactionblast.tools.TestUtility.BUG_RXN_DIR;
import static com.bioinceptionlabs.reactionblast.tools.TestUtility.KEGG_RXN_DIR;
import static com.bioinceptionlabs.reactionblast.tools.TestUtility.MACIE_RXN;
import static com.bioinceptionlabs.reactionblast.tools.TestUtility.OTHER_RXN;
import static com.bioinceptionlabs.reactionblast.tools.TestUtility.RHEA_RXN_DIR;
import static org.junit.Assert.assertNotNull;
import static org.junit.Assert.assertTrue;

/**
 * Checks mapping coverage for the reaction collections in the test resources.
 *
 * @author Syed Asad Rahman <asad.rahman@bioinceptionlabs.com>
 */
@Category(FullRegression.class)
public class AllRXNTest extends MappingUtility {

    @Test
    public void testAllKEGG() throws Exception {
        checkCoverage("KEGG", KEGG_RXN_DIR, 0.80);
    }

    @Test
    public void testAllMACiE() throws Exception {
        checkCoverage("MACiE", MACIE_RXN, 0.70);
    }

    @Test
    public void testAllRHEA() throws Exception {
        checkCoverage("RHEA", RHEA_RXN_DIR, 0.70);
    }

    @Test
    public void testAllBRENDA() throws Exception {
        checkCoverage("BRENDA", BRENDA_RXN_DIR, 0.60);
    }

    @Test
    public void testAllBugCases() throws Exception {
        checkCoverage("Bug cases", BUG_RXN_DIR, 0.50);
    }

    @Test
    public void testAllOther() throws Exception {
        checkCoverage("Other", OTHER_RXN, 0.60);
    }

    private void checkCoverage(String name, String directory, double minimumCoverage) throws Exception {
        URL resource = getClass().getClassLoader().getResource(directory);
        assertNotNull("Missing reaction collection " + directory, resource);
        List<String> filenames;
        try (var files = Files.list(Path.of(resource.toURI()))) {
            filenames = files.map(path -> path.getFileName().toString())
                    .filter(filename -> filename.endsWith(".rxn"))
                    .sorted()
                    .toList();
        }
        int mapped = 0;
        for (String filename : filenames) {
            String id = filename.substring(0, filename.length() - ".rxn".length());
            try {
                ReactionMechanismTool result = testReactions(id, directory);
                if (result != null && result.getSelectedSolution() != null) {
                    mapped++;
                } else {
                    System.out.println("  " + name + " no solution: " + id);
                }
            } catch (Exception e) {
                System.out.println("  " + name + " error: " + id + " - " + e.getMessage());
            }
        }
        System.out.printf("%s: %d/%d mapped (%d failures)%n",
                name, mapped, filenames.size(), filenames.size() - mapped);
        assertTrue(name + " mapping coverage should exceed " + minimumCoverage,
                mapped > filenames.size() * minimumCoverage);
    }
}
