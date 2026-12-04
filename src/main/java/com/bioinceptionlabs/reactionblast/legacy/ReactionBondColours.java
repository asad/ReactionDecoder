/*
 * Copyright (c) 2018-2026. BioInception Labs Pvt. Ltd.
 *
 * This program is free software under the GNU Lesser General Public License,
 * version 3 or later.
 */
package com.bioinceptionlabs.reactionblast.legacy;

import com.bioinceptionlabs.reactionblast.mechanism.BondChangeCalculator.ECBLAST_BOND_CHANGE_FLAGS;
import java.awt.Color;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Objects;
import java.util.Set;
import org.openscience.cdk.interfaces.IAtom;
import org.openscience.cdk.interfaces.IAtomContainer;
import org.openscience.cdk.interfaces.IAtomContainerSet;
import org.openscience.cdk.interfaces.IBond;
import org.openscience.cdk.interfaces.IChemObject;
import org.openscience.cdk.interfaces.IReaction;

import static com.bioinceptionlabs.reactionblast.mechanism.BondChangeCalculator.ECBLAST_FLAGS.BOND_CHANGE_INFORMATION;

/**
 * Colours conserved mapped fragments and edited bonds in a reaction drawing.
 */
final class ReactionBondColours {

    private static final int TINT_ALPHA = 82;
    private static final Color FORMED = tint(0x489B76);
    private static final Color CLEAVED = tint(0xC76629);
    private static final Color ORDER_CHANGED = tint(0x8668BD);
    private static final Color[] FRAGMENTS = {
        tint(0x7AB7E6), tint(0xDDA844), tint(0x8E74B8), tint(0x789DA6), tint(0xC4779D)
    };

    private ReactionBondColours() {
    }

    static Map<Color, List<IBond>> forReaction(IReaction reaction) {
        Map<Integer, IAtom> reactantAtoms = uniqueMappedAtoms(reaction.getReactants());
        Map<Integer, IAtom> productAtoms = uniqueMappedAtoms(reaction.getProducts());
        reactantAtoms.entrySet().removeIf(entry ->
                !sameElementAndIsotope(entry.getValue(), productAtoms.get(entry.getKey())));
        Set<Integer> matchedAtoms = reactantAtoms.keySet();
        Map<BondKey, IBond> reactantBonds = mappedBonds(reaction.getReactants(), matchedAtoms);
        Map<BondKey, IBond> productBonds = mappedBonds(reaction.getProducts(), matchedAtoms);

        Map<IBond, Color> bondColours = new LinkedHashMap<>();
        colourConservedBonds(reaction.getReactants(), productBonds, bondColours);
        colourChanges(reaction.getReactants(), reactantBonds, productBonds, CLEAVED, bondColours);
        colourChanges(reaction.getProducts(), productBonds, reactantBonds, FORMED, bondColours);

        Map<Color, List<IBond>> byColour = new LinkedHashMap<>();
        bondColours.forEach((bond, colour) ->
                byColour.computeIfAbsent(colour, key -> new ArrayList<>()).add(bond));
        return byColour;
    }

    private static Map<Integer, IAtom> uniqueMappedAtoms(IAtomContainerSet side) {
        Map<Integer, IAtom> atoms = new HashMap<>();
        Set<Integer> duplicates = new HashSet<>();
        for (IAtomContainer molecule : side.atomContainers()) {
            for (IAtom atom : molecule.atoms()) {
                int number = atom.getMapIdx();
                if (number > 0 && atoms.putIfAbsent(number, atom) != null) {
                    duplicates.add(number);
                }
            }
        }
        duplicates.forEach(atoms::remove);
        return atoms;
    }

    private static Map<BondKey, IBond> mappedBonds(IAtomContainerSet side, Set<Integer> matchedAtoms) {
        Map<BondKey, IBond> bonds = new LinkedHashMap<>();
        for (IAtomContainer molecule : side.atomContainers()) {
            for (IBond bond : molecule.bonds()) {
                int begin = bond.getBegin().getMapIdx();
                int end = bond.getEnd().getMapIdx();
                if (matchedAtoms.contains(begin) && matchedAtoms.contains(end)) {
                    bonds.put(BondKey.of(bond), bond);
                }
            }
        }
        return bonds;
    }

    private static boolean sameElementAndIsotope(IAtom reactant, IAtom product) {
        return product != null && Objects.equals(reactant.getSymbol(), product.getSymbol())
                && Objects.equals(reactant.getMassNumber(), product.getMassNumber());
    }

    private static boolean isHeavyAtom(IAtom atom) {
        return !Objects.equals(atom.getAtomicNumber(), 1);
    }

    private static boolean sameOrder(IBond bond, IBond counterpart) {
        return counterpart != null && bond.isAromatic() == counterpart.isAromatic()
                && (bond.isAromatic() || bond.getOrder() == counterpart.getOrder());
    }

    /**
     * Fragments retain their reactant colour when they separate or join another molecule.
     */
    private static void colourConservedBonds(IAtomContainerSet reactants,
            Map<BondKey, IBond> productBonds, Map<IBond, Color> colours) {
        int nextColour = 0;
        for (IAtomContainer reactant : reactants.atomContainers()) {
            Color colour = null;
            for (IBond bond : reactant.bonds()) {
                IBond productBond = productBonds.get(BondKey.of(bond));
                if (!sameOrder(bond, productBond) || !isHeavyAtom(bond.getBegin()) || !isHeavyAtom(bond.getEnd())) {
                    continue;
                }
                if (colour == null) {
                    colour = fragmentColour(nextColour++);
                }
                colours.put(bond, colour);
                colours.put(productBond, colour);
            }
        }
    }

    private static void colourChanges(IAtomContainerSet side, Map<BondKey, IBond> bonds,
            Map<BondKey, IBond> opposite, Color unmatched, Map<IBond, Color> colours) {
        bonds.forEach((key, bond) -> {
            IBond counterpart = opposite.get(key);
            if (counterpart == null) {
                colours.put(bond, unmatched);
            } else if (!sameOrder(bond, counterpart)) {
                colours.put(bond, ORDER_CHANGED);
            }
        });
        for (IAtomContainer molecule : side.atomContainers()) {
            for (IBond bond : molecule.bonds()) {
                if (bond.getProperty(BOND_CHANGE_INFORMATION) instanceof ECBLAST_BOND_CHANGE_FLAGS change) {
                    Color colour = switch (change) {
                        case BOND_FORMED -> FORMED;
                        case BOND_CLEAVED -> CLEAVED;
                        case BOND_ORDER, BOND_ORDER_GAIN, BOND_ORDER_REDUCED, BOND_STEREO -> ORDER_CHANGED;
                        default -> unmatched;
                    };
                    colours.put(bond, colour);
                } else if (bond.is(IChemObject.REACTIVE_CENTER)) {
                    Color colour = colours.get(bond);
                    if (!FORMED.equals(colour) && !CLEAVED.equals(colour) && !ORDER_CHANGED.equals(colour)) {
                        colours.put(bond, ORDER_CHANGED);
                    }
                }
            }
        }
    }

    private static Color fragmentColour(int index) {
        if (index < FRAGMENTS.length) {
            return FRAGMENTS[index];
        }
        float hue = (float) ((0.57 + index * 0.6180339887498949) % 1);
        return tint(Color.HSBtoRGB(hue, 0.45f, 0.88f));
    }

    private static Color tint(int rgb) {
        return new Color((TINT_ALPHA << 24) | (rgb & 0x00FFFFFF), true);
    }

    private record BondKey(int first, int second) {
        private static BondKey of(IBond bond) {
            int begin = bond.getBegin().getMapIdx();
            int end = bond.getEnd().getMapIdx();
            return new BondKey(Math.min(begin, end), Math.max(begin, end));
        }
    }
}
