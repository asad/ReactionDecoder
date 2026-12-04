/*
 * Copyright (c) 2018-2026. BioInception Labs Pvt. Ltd.
 */
package com.bioinceptionlabs.aamtool;

import java.util.HashMap;
import java.util.HashSet;
import java.util.Map;
import java.util.Objects;
import java.util.Set;

import org.openscience.cdk.CDKConstants;
import org.openscience.cdk.interfaces.IAtom;
import org.openscience.cdk.interfaces.IAtomContainer;
import org.openscience.cdk.interfaces.IAtomContainerSet;
import org.openscience.cdk.interfaces.IBond;
import org.openscience.cdk.interfaces.IChemObject;
import org.openscience.cdk.interfaces.IDoubleBondStereochemistry;
import org.openscience.cdk.interfaces.IPseudoAtom;
import org.openscience.cdk.interfaces.IReaction;
import org.openscience.cdk.interfaces.IStereoElement;
import org.openscience.cdk.interfaces.ITetrahedralChirality;
import org.openscience.cdk.isomorphism.AtomMatcher;
import org.openscience.cdk.isomorphism.BondMatcher;
import org.openscience.cdk.isomorphism.VentoFoggia;
import org.openscience.cdk.isomorphism.matchers.IQueryAtom;
import org.openscience.cdk.isomorphism.matchers.IQueryBond;

import static com.bioinceptionlabs.aamtool.GoldenDatasetBenchmarkTest.getBenchmarkAtomId;

/** Compares complete sets of assignments and bond changes under one graph isomorphism. */
final class GoldenSymmetryScorer {
    private static final Object VERTEX_LABEL = new Object();
    private static final Object VIRTUAL_BOND = new Object();

    private static final AtomMatcher ATOMS = new AtomMatcher() {
        @Override
        public boolean matches(IAtom query, IAtom target) {
            return Objects.equals(query.getProperty(VERTEX_LABEL), target.getProperty(VERTEX_LABEL));
        }
    };

    private static final BondMatcher BONDS = new BondMatcher() {
        @Override
        public boolean matches(IBond query, IBond target) {
            return Objects.equals(query.getProperty(VIRTUAL_BOND), target.getProperty(VIRTUAL_BOND))
                    && query.isAromatic() == target.isAromatic()
                    && (query.isAromatic() || query.getOrder() == target.getOrder());
        }
    };

    private GoldenSymmetryScorer() {
    }

    static Result compare(IReaction original, Map<String, String> referenceMap, Map<String, String> prediction,
            Set<GoldenDatasetBenchmarkTest.BondChange> referenceChanges,
            Set<GoldenDatasetBenchmarkTest.BondChange> predictedChanges) throws CloneNotSupportedException {
        boolean atomMapping = referenceMap.equals(prediction)
                || referenceMap.size() == prediction.size()
                && identical(mappedGraph(original, referenceMap), mappedGraph(original, prediction));
        boolean bondChanges = referenceChanges.equals(predictedChanges)
                || referenceChanges.size() == predictedChanges.size()
                && identical(changeGraph(original, referenceChanges), changeGraph(original, predictedChanges));
        return new Result(atomMapping, bondChanges);
    }

    private static boolean identical(IAtomContainer reference, IAtomContainer prediction) {
        return VentoFoggia.findIdentical(reference, ATOMS, BONDS).matches(prediction);
    }

    private static IAtomContainer mappedGraph(IReaction reaction, Map<String, String> mapping)
            throws CloneNotSupportedException {
        IAtomContainer graph = reaction.getBuilder().newAtomContainer();
        Map<String, IAtom> positions = new HashMap<>();
        addSide(graph, reaction.getReactants(), Side.REACTANT, positions);
        addSide(graph, reaction.getProducts(), Side.PRODUCT, positions);
        mapping.forEach((reactant, product) -> addVirtualBond(graph, positions.get(reactant), positions.get(product)));
        return graph;
    }

    private static IAtomContainer changeGraph(IReaction reaction, Set<GoldenDatasetBenchmarkTest.BondChange> changes)
            throws CloneNotSupportedException {
        IAtomContainer graph = reaction.getBuilder().newAtomContainer();
        Map<String, IAtom> positions = new HashMap<>();
        addSide(graph, reaction.getReactants(), Side.REACTANT, positions);
        for (var change : changes) {
            IAtom event = graph.newAtom(0);
            event.setProperty(VERTEX_LABEL, new EventLabel(change.before(), change.after()));
            addVirtualBond(graph, event, positions.get(change.atoms().first()));
            addVirtualBond(graph, event, positions.get(change.atoms().second()));
        }
        return graph;
    }

    private static void addVirtualBond(IAtomContainer graph, IAtom first, IAtom second) {
        graph.newBond(first, second, IBond.Order.SINGLE).setProperty(VIRTUAL_BOND, true);
    }

    private static void addSide(IAtomContainer graph, IAtomContainerSet molecules, Side side,
            Map<String, IAtom> positions) throws CloneNotSupportedException {
        for (IAtomContainer original : molecules.atomContainers()) {
            IAtomContainer molecule = original.clone();
            Set<IAtom> fixed = fixedAtoms(molecule);
            int offset = graph.getAtomCount();
            graph.add(molecule);
            for (int index = 0; index < molecule.getAtomCount(); index++) {
                IAtom atom = graph.getAtom(offset + index);
                String position = getBenchmarkAtomId(atom);
                positions.put(position, atom);
                atom.setMapIdx(0);
                atom.removeProperty(CDKConstants.ATOM_ATOM_MAPPING);
                atom.removeProperty(CDKConstants.COMPONENT_GROUP);
                atom.setProperty(VERTEX_LABEL, new AtomLabel(side, atom.getAtomicNumber(), atom.getSymbol(),
                        atom.getMassNumber(), atom.getFormalCharge(), atom.getImplicitHydrogenCount(),
                        molecule.getConnectedSingleElectronsCount(molecule.getAtom(index)), atom.isAromatic(),
                        atom instanceof IPseudoAtom pseudo ? pseudo.getLabel() : null,
                        fixed.contains(molecule.getAtom(index)) ? position : null));
            }
        }
    }

    /** Keep query constraints and stereo outside CDK's tetrahedral and double-bond filter in place. */
    private static Set<IAtom> fixedAtoms(IAtomContainer molecule) {
        Set<IAtom> fixed = new HashSet<>();
        for (IAtom atom : molecule.atoms()) {
            if (atom instanceof IQueryAtom) {
                fixed.add(atom);
            }
        }
        boolean query = !fixed.isEmpty();
        for (IBond bond : molecule.bonds()) {
            if (bond instanceof IQueryBond) {
                fixAtoms(fixed, bond);
            }
        }
        for (IStereoElement<?, ?> stereo : molecule.stereoElements()) {
            if (query || !(stereo instanceof ITetrahedralChirality || stereo instanceof IDoubleBondStereochemistry)) {
                fixAtoms(fixed, stereo.getFocus());
                for (IChemObject carrier : stereo.getCarriers()) {
                    fixAtoms(fixed, carrier);
                }
            }
        }
        return fixed;
    }

    private static void fixAtoms(Set<IAtom> fixed, IChemObject object) {
        if (object instanceof IAtom atom) {
            fixed.add(atom);
        } else if (object instanceof IBond bond) {
            bond.atoms().forEach(fixed::add);
        }
    }

    record Result(boolean atomMapping, boolean bondChanges) {
    }

    private enum Side {
        REACTANT, PRODUCT
    }

    private record AtomLabel(Side side, Integer element, String symbol, Integer isotope, Integer charge,
            Integer hydrogens, int radicals, boolean aromatic, String pseudoLabel, String fixedPosition) {
    }

    private record EventLabel(String before, String after) {
    }
}
