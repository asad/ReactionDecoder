package com.bioinceptionlabs.aamtool;

import com.bioinceptionlabs.reactionblast.legacy.ImageGenerator;
import java.awt.Color;
import java.awt.image.BufferedImage;
import java.io.File;
import javax.imageio.ImageIO;
import org.junit.Rule;
import org.junit.Test;
import org.junit.rules.TemporaryFolder;
import org.openscience.cdk.renderer.color.CDK2DAtomColors;
import org.openscience.cdk.silent.SilentChemObjectBuilder;
import org.openscience.cdk.smiles.SmilesParser;

import static com.bioinceptionlabs.reactionblast.mapping.IMappingAlgorithm.USER_DEFINED;
import static com.bioinceptionlabs.reactionblast.mechanism.BondChangeCalculator.ECBLAST_BOND_CHANGE_FLAGS.BOND_ORDER;
import static com.bioinceptionlabs.reactionblast.mechanism.BondChangeCalculator.ECBLAST_FLAGS.BOND_CHANGE_INFORMATION;
import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertNotEquals;
import static org.junit.Assert.assertNotNull;
import static org.junit.Assert.assertNull;
import static org.junit.Assert.assertTrue;

public class ReactionDepictionTest {
    private static final Color ORDER_CHANGE = new Color(0xD8CEEA);
    private static final Color CLEAVED_BOND = new Color(0xEDCEBA);
    private static final Color FORMED_BOND = new Color(0xC4DFD3);
    private static final Color FIRST_FRAGMENT = new Color(0xD4E8F7);
    private static final Color SECOND_FRAGMENT = new Color(0xF4E3C3);
    private static final int CHANNEL_TOLERANCE = 3;

    @Rule
    public final TemporaryFolder temporaryFolder = new TemporaryFolder();

    @Test
    public void usesTheSuppliedMapForAnnotation() throws Exception {
        var reaction = ChemicalFormatParser.parseReactionSMILES(
                "[CH3:1][CH2:2][Br:3].[OH-:4]>>[CH3:1][CH2:2][OH:4].[Br-:3]").getFirst();
        var annotation = Annotator.getReactionMechanismTool(reaction, false, true, false);

        assertEquals(USER_DEFINED, annotation.getSelectedSolution().getAlgorithmID());
    }

    @Test
    public void rejectsSuppliedLabelsThatPairDifferentElements() throws Exception {
        var reaction = ChemicalFormatParser.parseReactionSMILES(
                "[CH3:1][CH2:2][Br:3].[OH-:4]>>[CH3:2][CH2:4][OH:1].[Br-:3]").getFirst();
        var annotation = Annotator.getReactionMechanismTool(reaction, false, true, false);

        assertNotEquals(USER_DEFINED, annotation.getSelectedSolution().getAlgorithmID());
    }

    @Test
    public void writesBothViewsWithBondChangeTints() throws Exception {
        var parser = new SmilesParser(SilentChemObjectBuilder.getInstance());
        var reaction = parser.parseReactionSmiles("[CH2:1]=[CH2:2]>>[CH3:1][CH3:2]");
        var reactant = reaction.getReactants().getAtomContainer(0);
        reactant.getBond(0).setProperty(BOND_CHANGE_INFORMATION, BOND_ORDER);

        File mapping = new File(temporaryFolder.getRoot(), "mapping.png");
        File centre = new File(temporaryFolder.getRoot(), "centre.png");
        ImageGenerator.writeAtomMapping(reaction, mapping);
        ImageGenerator.writeReactionCentre(reaction, centre);

        BufferedImage mappingImage = ImageIO.read(mapping);
        assertNotNull(mappingImage);
        assertEquals(Color.WHITE.getRGB(), mappingImage.getRGB(0, 0));
        assertTrue(containsColour(mappingImage, ORDER_CHANGE, 0, mappingImage.getWidth()));
        BufferedImage centreImage = ImageIO.read(centre);
        assertNotNull(centreImage);
        assertEquals(Color.WHITE.getRGB(), centreImage.getRGB(0, 0));
        assertTrue(containsColour(centreImage, ORDER_CHANGE, 0, centreImage.getWidth()));
        assertNull(reactant.getAtom(0).getPoint2d());
    }

    @Test
    public void sharesFragmentColoursWhileKeepingElementColours() throws Exception {
        var parser = new SmilesParser(SilentChemObjectBuilder.getInstance());
        var reaction = parser.parseReactionSmiles(
                "[CH3:1][CH2:2][Br:3].[OH-:4].[CH3:5][OH:6]>>[CH3:1][CH2:2][OH:4].[Br-:3].[CH3:5][OH:6]");
        var methanol = reaction.getReactants().getAtomContainer(2);
        Color oxygenColour = new CDK2DAtomColors().getAtomColor(methanol.getAtom(1));

        File mapping = new File(temporaryFolder.getRoot(), "fragments.png");
        ImageGenerator.writeAtomMapping(reaction, mapping);
        BufferedImage image = ImageIO.read(mapping);
        assertNotNull(image);

        assertTrue("First conserved fragment uses the same colour on both sides",
                containsColourOnBothSides(image, FIRST_FRAGMENT));
        assertTrue("Second conserved fragment uses the same colour on both sides",
                containsColourOnBothSides(image, SECOND_FRAGMENT));
        assertTrue("Oxygen uses its element colour on both sides",
                containsColourOnBothSides(image, oxygenColour));
        int middle = image.getWidth() / 2;
        assertTrue("The cleaved bond has a peach tint on the reactant side",
                containsColour(image, CLEAVED_BOND, 0, middle));
        assertTrue("The formed bond has a green tint on the product side",
                containsColour(image, FORMED_BOND, middle, image.getWidth()));
    }

    private static boolean containsColourOnBothSides(BufferedImage image, Color colour) {
        int middle = image.getWidth() / 2;
        return containsColour(image, colour, 0, middle)
                && containsColour(image, colour, middle, image.getWidth());
    }

    private static boolean containsColour(BufferedImage image, Color colour, int firstColumn, int endColumn) {
        for (int row = 0; row < image.getHeight(); row++) {
            for (int column = firstColumn; column < endColumn; column++) {
                int pixel = image.getRGB(column, row);
                if (Math.abs(((pixel >>> 16) & 0xFF) - colour.getRed()) <= CHANNEL_TOLERANCE
                        && Math.abs(((pixel >>> 8) & 0xFF) - colour.getGreen()) <= CHANNEL_TOLERANCE
                        && Math.abs((pixel & 0xFF) - colour.getBlue()) <= CHANNEL_TOLERANCE) {
                    return true;
                }
            }
        }
        return false;
    }
}
