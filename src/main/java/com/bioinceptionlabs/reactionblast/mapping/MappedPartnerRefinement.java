/*
 * Copyright (c) 2026. BioInception Labs Pvt. Ltd.
 */
package com.bioinceptionlabs.reactionblast.mapping;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.Comparator;
import java.util.IdentityHashMap;
import java.util.List;
import java.util.Map;
import java.util.Objects;
import org.openscience.cdk.AtomRef;
import org.openscience.cdk.BondRef;
import org.openscience.cdk.interfaces.IAtom;
import org.openscience.cdk.interfaces.IAtomContainer;
import org.openscience.cdk.interfaces.IAtomContainerSet;
import org.openscience.cdk.interfaces.IBond;
import org.openscience.cdk.interfaces.IPseudoAtom;
import org.openscience.cdk.interfaces.IReaction;
import org.openscience.cdk.isomorphism.matchers.IQueryAtom;
import org.openscience.cdk.isomorphism.matchers.IQueryBond;

/** Reduces bond edits by exchanging compatible partners within mapped components. */
final class MappedPartnerRefinement {

    private static final int MAX_MAPPED_ATOMS = 64;
    private static final int MAX_SWAPS = 3;

    private MappedPartnerRefinement() {
    }

    /** Preserves the mapped atom sets, replacing only partners of existing map entries. */
    static void improve(IReaction reaction, Map<IAtom, IAtom> mappings) {
        int size = mappings.size();
        if (size < 2 || size > MAX_MAPPED_ATOMS || Thread.currentThread().isInterrupted()) {
            return;
        }

        Map<IAtom, IAtom> reactantIndices = new IdentityHashMap<>();
        for (IAtom atom : mappings.keySet()) {
            if (reactantIndices.put(AtomRef.deref(atom), atom) != null) {
                return;
            }
        }
        List<IAtom> reactants = orderedReactants(reaction.getReactants(), reactantIndices);
        if (reactants.size() != size) {
            return;
        }
        Side reactantSide = Side.of(reactants, reaction.getReactants());
        if (reactantSide == null) {
            return;
        }

        List<IAtom> products = reactants.stream().map(mappings::get).toList();
        Side productSide = Side.of(products, reaction.getProducts());
        if (productSide == null) {
            return;
        }

        int[] productIndices = new int[size];
        for (int index = 0; index < size; index++) {
            productIndices[index] = index;
        }

        int swaps = 0;
        for (; swaps < MAX_SWAPS; swaps++) {
            if (Thread.currentThread().isInterrupted()) {
                return;
            }
            boolean[] centre = changedAtoms(reactantSide, productSide, productIndices);
            int bestDecrease = 0;
            int bestFirst = -1;
            int bestSecond = -1;
            for (int first = 0; first < size; first++) {
                for (int second = first + 1; second < size; second++) {
                    if ((!centre[first] && !centre[second]) || !reactantSide.compatible[first][second]) {
                        continue;
                    }
                    int firstProduct = productIndices[first];
                    int secondProduct = productIndices[second];
                    if (!productSide.compatible[firstProduct][secondProduct]
                            || !sameElementAndIsotope(reactants.get(first), products.get(secondProduct))) {
                        continue;
                    }
                    int decrease = editDecrease(reactantSide, productSide, productIndices, first, second);
                    if (decrease > bestDecrease) {
                        bestDecrease = decrease;
                        bestFirst = first;
                        bestSecond = second;
                    }
                }
            }
            if (bestDecrease == 0) {
                break;
            }
            int firstProduct = productIndices[bestFirst];
            productIndices[bestFirst] = productIndices[bestSecond];
            productIndices[bestSecond] = firstProduct;
        }

        if (swaps > 0 && !Thread.currentThread().isInterrupted()) {
            for (int index = 0; index < size; index++) {
                if (productIndices[index] != index) {
                    mappings.put(reactants.get(index), products.get(productIndices[index]));
                }
            }
        }
    }

    private static List<IAtom> orderedReactants(IAtomContainerSet molecules, Map<IAtom, IAtom> reactantIndices) {
        List<IAtom> atoms = new ArrayList<>(reactantIndices.size());
        for (IAtomContainer molecule : molecules.atomContainers()) {
            for (IAtom atom : molecule.atoms()) {
                IAtom mappedAtom = reactantIndices.get(AtomRef.deref(atom));
                if (mappedAtom != null) {
                    atoms.add(mappedAtom);
                }
            }
        }
        atoms.sort(Comparator.comparingInt(atom -> {
            Object rank = atom.getProperty("OLD_RANK");
            return rank instanceof Integer index ? index : Integer.MAX_VALUE;
        }));
        return atoms;
    }

    private static boolean[] changedAtoms(Side reactant, Side product, int[] mapping) {
        boolean[] result = new boolean[mapping.length];
        for (int first = 0; first < mapping.length; first++) {
            for (int second = first + 1; second < mapping.length; second++) {
                if (reactant.bonds[first][second] != product.bonds[mapping[first]][mapping[second]]) {
                    result[first] = true;
                    result[second] = true;
                }
            }
        }
        return result;
    }

    private static int editDecrease(Side reactant, Side product, int[] mapping, int first, int second) {
        int decrease = 0;
        int connectivityDecrease = 0;
        boolean changesConnectivity = false;
        for (int neighbour = 0; neighbour < mapping.length; neighbour++) {
            if (neighbour == first || neighbour == second) {
                continue;
            }
            int firstReactantBond = reactant.bonds[first][neighbour];
            int secondReactantBond = reactant.bonds[second][neighbour];
            int firstProductBond = product.bonds[mapping[first]][mapping[neighbour]];
            int secondProductBond = product.bonds[mapping[second]][mapping[neighbour]];
            if (firstProductBond == secondProductBond) {
                continue;
            }
            if (firstReactantBond != secondReactantBond) {
                decrease += difference(firstReactantBond, firstProductBond)
                        + difference(secondReactantBond, secondProductBond)
                        - difference(firstReactantBond, secondProductBond)
                        - difference(secondReactantBond, firstProductBond);
            }
            int oldFirstEdit = connectivityDifference(firstReactantBond, firstProductBond);
            int oldSecondEdit = connectivityDifference(secondReactantBond, secondProductBond);
            int newFirstEdit = connectivityDifference(firstReactantBond, secondProductBond);
            int newSecondEdit = connectivityDifference(secondReactantBond, firstProductBond);
            connectivityDecrease += oldFirstEdit + oldSecondEdit - newFirstEdit - newSecondEdit;
            changesConnectivity |= oldFirstEdit != newFirstEdit || oldSecondEdit != newSecondEdit;
        }
        return connectivityDecrease > 0 || !changesConnectivity ? decrease : 0;
    }

    private static int difference(int firstBond, int secondBond) {
        return firstBond == secondBond ? 0 : 1;
    }

    private static int connectivityDifference(int firstBond, int secondBond) {
        return (firstBond == 0) == (secondBond == 0) ? 0 : 1;
    }

    private static boolean sameElementAndIsotope(IAtom first, IAtom second) {
        return Objects.equals(first.getAtomicNumber(), second.getAtomicNumber())
                && Objects.equals(first.getSymbol(), second.getSymbol())
                && Objects.equals(first.getMassNumber(), second.getMassNumber());
    }

    @SuppressWarnings("deprecation")
    private static boolean hasStereoDrawing(IAtomContainer molecule, IBond bond) {
        IBond.Stereo stereo = bond.getStereo();
        if (stereo == IBond.Stereo.E_Z_BY_COORDINATES) {
            return !bond.isAromatic() && molecule.getConnectedBondsCount(bond.getBegin()) > 1
                    && molecule.getConnectedBondsCount(bond.getEnd()) > 1;
        }
        return stereo != null && stereo != IBond.Stereo.NONE;
    }

    private record Side(int[][] bonds, boolean[][] compatible) {

        private static Side of(List<IAtom> atoms, IAtomContainerSet molecules) {
            int size = atoms.size();
            boolean[] explicitHydrogen = new boolean[size];
            int[] components = new int[size];
            Arrays.fill(components, -1);
            int[][] bonds = new int[size][size];
            Map<IAtom, Integer> indices = new IdentityHashMap<>();
            for (int index = 0; index < size; index++) {
                IAtom atom = atoms.get(index);
                if (atom == null || indices.put(AtomRef.deref(atom), index) != null) {
                    return null;
                }
            }
            for (int component = 0; component < molecules.getAtomContainerCount(); component++) {
                IAtomContainer molecule = molecules.getAtomContainer(component);
                if (molecule.stereoElements().iterator().hasNext()) {
                    return null;
                }
                for (IAtom atom : molecule.atoms()) {
                    IAtom base = AtomRef.deref(atom);
                    if (base instanceof IPseudoAtom || base instanceof IQueryAtom) {
                        return null;
                    }
                    Integer index = indices.get(base);
                    if (index != null) {
                        components[index] = component;
                    }
                }
                for (IBond bond : molecule.bonds()) {
                    if (BondRef.deref(bond) instanceof IQueryBond || hasStereoDrawing(molecule, bond)) {
                        return null;
                    }
                    Integer first = indices.get(AtomRef.deref(bond.getBegin()));
                    Integer second = indices.get(AtomRef.deref(bond.getEnd()));
                    if (first != null && second != null) {
                        int type = bond.isAromatic() ? -1 : bond.getOrder() == null ? 1 : bond.getOrder().ordinal() + 2;
                        bonds[first][second] = type;
                        bonds[second][first] = type;
                    }
                    if (first != null && Objects.equals(bond.getEnd().getAtomicNumber(), 1)) {
                        explicitHydrogen[first] = true;
                    }
                    if (second != null && Objects.equals(bond.getBegin().getAtomicNumber(), 1)) {
                        explicitHydrogen[second] = true;
                    }
                }
            }

            boolean[][] compatible = new boolean[size][size];
            boolean hasCompatiblePair = false;
            for (int first = 0; first < size; first++) {
                if (components[first] < 0) {
                    return null;
                }
                for (int second = first + 1; second < size; second++) {
                    if (components[first] == components[second] && !explicitHydrogen[first] && !explicitHydrogen[second]
                            && sameClass(atoms.get(first), atoms.get(second))) {
                        compatible[first][second] = true;
                        compatible[second][first] = true;
                        hasCompatiblePair = true;
                    }
                }
            }
            return hasCompatiblePair ? new Side(bonds, compatible) : null;
        }

        private static boolean sameClass(IAtom first, IAtom second) {
            Integer atomicNumber = first.getAtomicNumber();
            return atomicNumber != null && atomicNumber > 1 && sameElementAndIsotope(first, second)
                    && Objects.equals(first.getFormalCharge(), second.getFormalCharge())
                    && first.isAromatic() == second.isAromatic();
        }
    }
}
