/*
 * Copyright (C) 2007-2026 Syed Asad Rahman <asad.rahman@bioinceptionlabs.com>.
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
package com.bioinceptionlabs.reactionblast.legacy;

import java.awt.AlphaComposite;
import java.awt.Color;
import java.awt.Graphics2D;
import java.awt.Image;
import java.awt.image.BufferedImage;
import java.io.File;
import java.io.IOException;
import java.nio.file.Files;
import javax.imageio.ImageIO;
import org.openscience.cdk.CDKConstants;
import org.openscience.cdk.depict.Depiction;
import org.openscience.cdk.depict.DepictionGenerator;
import org.openscience.cdk.exception.CDKException;
import org.openscience.cdk.interfaces.IAtom;
import org.openscience.cdk.interfaces.IAtomContainer;
import org.openscience.cdk.interfaces.IReaction;
import org.openscience.cdk.interfaces.IReactionSet;
import org.openscience.cdk.renderer.generators.standard.StandardGenerator;
import org.openscience.cdk.silent.SilentChemObjectBuilder;
import org.openscience.cdk.tools.ILoggingTool;
import org.openscience.smsd.AtomAtomMapping;

import static org.openscience.cdk.tools.LoggingToolFactory.createLoggingTool;

/**
 * Writes CDK reaction depictions with atom maps and coloured bonds.
 *
 * @author Syed Asad Rahman <asad.rahman@bioinceptionlabs.com>
 */
public class ImageGenerator {

    private static final ILoggingTool LOGGER = createLoggingTool(ImageGenerator.class);
    private static final Color MAP_NUMBER = new Color(0x496172);
    private static final double STANDARD_ZOOM = 2.0;
    private static final double SMALL_ZOOM = 1.0;

    private enum View {
        REACTION, CENTRE, MAPPING
    }

    private final IReactionSet comparisons = SilentChemObjectBuilder.getInstance()
            .newInstance(IReactionSet.class);

    /** Return a blank image of the given dimensions. */
    public static Image getBlankImage(int width, int height) {
        return new BufferedImage(width, height, BufferedImage.TYPE_INT_ARGB);
    }

    /** Write a reaction layout with coloured bond changes. */
    public static void writeReactionCentre(IReaction reaction, File output)
            throws CDKException, IOException, CloneNotSupportedException {
        writeReaction(reaction, output, View.CENTRE, STANDARD_ZOOM);
    }

    /** Write a reaction layout with atom-map numbers and coloured bonds. */
    public static void writeAtomMapping(IReaction reaction, File output)
            throws CDKException, IOException, CloneNotSupportedException {
        writeReaction(reaction, output, View.MAPPING, STANDARD_ZOOM);
    }

    /** Write a small reaction layout. */
    public static void LeftToRightReactionLayoutImageSmall(
            IReaction reaction, String name, String dir) {
        drawReaction(dir, reaction, name, View.REACTION, SMALL_ZOOM);
    }

    /** Write a small reaction layout with coloured bond changes. */
    public static void LeftToRightReactionCenterImageSmall(
            IReaction reaction, String name, String dir) {
        drawReaction(dir, reaction, name, View.CENTRE, SMALL_ZOOM);
    }

    /** Write a small atom-map image using the CDK reaction layout. */
    public static void TopToBottomReactionLayoutImageSmall(
            IReaction reaction, String name, String dir) {
        drawReaction(dir, reaction, name, View.MAPPING, SMALL_ZOOM);
    }

    /** Write a reaction layout. */
    public static void LeftToRightReactionLayoutImage(
            IReaction reaction, String name, String dir) {
        drawReaction(dir, reaction, name, View.REACTION, STANDARD_ZOOM);
    }

    /** Write a reaction layout with coloured bond changes. */
    public static void LeftToRightReactionCenterImage(
            IReaction reaction, String name, String dir) {
        drawReaction(dir, reaction, name, View.CENTRE, STANDARD_ZOOM);
    }

    /** Write an atom-map image using the CDK reaction layout. */
    public static void TopToBottomReactionLayoutImage(
            IReaction reaction, String name, String dir) {
        drawReaction(dir, reaction, name, View.MAPPING, STANDARD_ZOOM);
    }

    /** Write a reaction layout. */
    public void drawLeftToRightReactionLayout(Object fileOrDir, IReaction reaction, String name) {
        drawReaction(fileOrDir, reaction, name, View.REACTION, STANDARD_ZOOM);
    }

    /** Write an atom-map image using the CDK reaction layout. */
    public void drawTopToBottomReactionLayout(Object fileOrDir, IReaction reaction, String name) {
        drawReaction(fileOrDir, reaction, name, View.MAPPING, STANDARD_ZOOM);
    }

    /** Add a mapped pair to the next comparison image. */
    public void addImages(IAtomContainer query, IAtomContainer target, String label,
            AtomAtomMapping mapping) {
        try {
            IAtomContainer reactant = query.clone();
            IAtomContainer product = target.clone();
            for (IAtom atom : reactant.atoms()) {
                atom.setMapIdx(0);
            }
            for (IAtom atom : product.atoms()) {
                atom.setMapIdx(0);
            }
            mapping.getMappingsByIndex().forEach((queryIndex, targetIndex) -> {
                int mapIndex = queryIndex + 1;
                reactant.getAtom(queryIndex).setMapIdx(mapIndex);
                product.getAtom(targetIndex).setMapIdx(mapIndex);
            });
            IReaction comparison = comparisons.getBuilder().newReaction();
            comparison.addReactant(reactant);
            comparison.addProduct(product);
            comparison.setProperty(CDKConstants.TITLE, label);
            comparisons.addReaction(comparison);
        } catch (CloneNotSupportedException e) {
            LOGGER.error("Unable to copy the mapped molecules", e);
        }
    }

    /** Write the collected molecule comparisons. */
    public void createImage(String path, String queryLabel, String targetLabel) {
        if (comparisons.getReactionCount() == 0) {
            return;
        }
        try {
            DepictionGenerator generator = generator(View.MAPPING, STANDARD_ZOOM)
                    .withRxnTitle().withMolTitle();
            for (IReaction comparison : comparisons.reactions()) {
                comparison.getReactants().getAtomContainer(0).setTitle(queryLabel);
                comparison.getProducts().getAtomContainer(0).setTitle(targetLabel);
                generator = withBondColours(generator, comparison);
            }
            writePng(generator.depict(comparisons), new File(path));
        } catch (CDKException | IOException e) {
            LOGGER.error("Unable to generate the mapping image", e);
        }
    }

    private static void drawReaction(Object fileOrDir, IReaction reaction, String name, View view, double zoom) {
        File path = new File(fileOrDir.toString());
        File output = path.isDirectory() || !path.getName().endsWith(".png")
                ? new File(path, name + ".png") : path;
        try {
            writeReaction(reaction, output, view, zoom);
        } catch (CDKException | IOException | CloneNotSupportedException e) {
            LOGGER.error("Unable to generate the reaction image", e);
        }
    }

    private static void writeReaction(IReaction reaction, File output, View view, double zoom)
            throws CDKException, IOException, CloneNotSupportedException {
        IReaction copy = (IReaction) reaction.clone();
        DepictionGenerator generator = generator(view, zoom).withRxnTitle();
        if (view != View.REACTION) {
            generator = withBondColours(generator, copy);
        }
        writePng(generator.depict(copy), output);
    }

    private static DepictionGenerator withBondColours(DepictionGenerator generator, IReaction reaction) {
        for (var group : ReactionBondColours.forReaction(reaction).entrySet()) {
            generator = generator.withHighlight(group.getValue(), group.getKey());
        }
        return generator;
    }

    private static DepictionGenerator generator(View view, double zoom) {
        DepictionGenerator generator = new DepictionGenerator()
                .withAtomColors().withBackgroundColor(Color.WHITE).withMargin(8).withZoom(zoom)
                .withParam(StandardGenerator.Highlighting.class, StandardGenerator.HighlightStyle.OuterGlow)
                .withParam(StandardGenerator.OuterGlowWidth.class, 3.0);
        return view == View.MAPPING ? generator.withAtomMapNumbers().withAnnotationColor(MAP_NUMBER)
                : generator;
    }

    private static void writePng(Depiction depiction, File output) throws IOException {
        Files.createDirectories(output.toPath().toAbsolutePath().getParent());
        BufferedImage image = depiction.toImg();
        Graphics2D background = image.createGraphics();
        try {
            background.setComposite(AlphaComposite.DstOver);
            background.setColor(Color.WHITE);
            background.fillRect(0, 0, image.getWidth(), image.getHeight());
        } finally {
            background.dispose();
        }
        if (!ImageIO.write(image, Depiction.PNG_FMT, output)) {
            throw new IOException("No PNG writer is available");
        }
    }

}
