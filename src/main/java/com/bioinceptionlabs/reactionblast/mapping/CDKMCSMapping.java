/*
 * Copyright (c) 2026. BioInception Labs Pvt. Ltd.
 */
package com.bioinceptionlabs.reactionblast.mapping;

import com.bioinception.smsd.core.ChemOptions;
import com.bioinception.smsd.core.MCS;
import java.util.ArrayList;
import java.util.List;
import java.util.Objects;
import java.util.concurrent.TimeUnit;
import org.openscience.cdk.AtomRef;
import org.openscience.cdk.BondRef;
import org.openscience.cdk.exception.CDKException;
import org.openscience.cdk.interfaces.IAtom;
import org.openscience.cdk.interfaces.IAtomContainer;
import org.openscience.cdk.interfaces.IBond;
import org.openscience.cdk.interfaces.IPseudoAtom;
import org.openscience.cdk.isomorphism.matchers.Expr;
import org.openscience.cdk.isomorphism.matchers.IQueryAtom;
import org.openscience.cdk.isomorphism.matchers.IQueryAtomContainer;
import org.openscience.cdk.isomorphism.matchers.IQueryBond;
import org.openscience.smsd.AtomAtomMapping;
import org.openscience.smsd.AtomBondMatcher.AtomMatcher;
import org.openscience.smsd.AtomBondMatcher.BondMatcher;
import org.openscience.smsd.BaseMapping;

/** Adapts CDK's native MCS search and applies the existing reaction mapping scores. */
final class CDKMCSMapping extends BaseMapping {

    private static final int MAX_MATCHES = 8;
    private final boolean complete;

    static boolean supports(IAtomContainer query, IAtomContainer target, MCS.Options options) {
        return options != null
                && options.timeoutMillis > 0
                && options.atomWeights == null
                && (options.excludedTargetAtoms == null || options.excludedTargetAtoms.isEmpty())
                && options.minFragmentAtoms == 1
                && options.maxFragments == Integer.MAX_VALUE
                && options.nodeLimit <= 0
                && options.cancellation == null
                && isOrdinaryMolecule(query)
                && isOrdinaryMolecule(target);
    }

    private static boolean isOrdinaryMolecule(IAtomContainer molecule) {
        if (molecule == null || molecule instanceof IQueryAtomContainer || molecule.getBondCount() == 0) {
            return false;
        }
        for (IAtom atom : molecule.atoms()) {
            IAtom base = AtomRef.deref(atom);
            Integer atomicNumber = base.getAtomicNumber();
            if (base instanceof IPseudoAtom || base instanceof IQueryAtom || atomicNumber == null || atomicNumber < 1) {
                return false;
            }
        }
        for (IBond bond : molecule.bonds()) {
            if (BondRef.deref(bond) instanceof IQueryBond) {
                return false;
            }
        }
        return true;
    }

    CDKMCSMapping(IAtomContainer query, IAtomContainer target, AtomMatcher atomMatcher,
            BondMatcher bondMatcher, MCS.Options options, long timeoutMillis) throws CDKException {
        super(query, target, atomMatcher, bondMatcher);
        if (timeoutMillis <= 0 || Thread.currentThread().isInterrupted()) {
            complete = false;
            return;
        }

        ChemOptions chemistry = buildChemOptions();
        List<Expr.Type> matching = new ArrayList<>(List.of(Expr.Type.ELEMENT, Expr.Type.ISOTOPE));
        if (chemistry.matchFormalCharge) {
            matching.add(Expr.Type.FORMAL_CHARGE);
        }
        if (chemistry.ringMatchesRingOnly) {
            matching.add(Expr.Type.IS_IN_RING);
            matching.add(Expr.Type.IS_IN_CHAIN);
        }
        boolean matchBondOrder = chemistry.matchBondOrder != ChemOptions.BondOrderMode.ANY;
        boolean matchAromaticity = chemistry.aromaticityMode == ChemOptions.AromaticityMode.STRICT;
        if (matchBondOrder) {
            matching.add(Expr.Type.ALIPHATIC_ORDER);
        }
        if (matchBondOrder || matchAromaticity) {
            matching.add(Expr.Type.IS_AROMATIC);
        }
        if (matchAromaticity) {
            matching.add(Expr.Type.IS_ALIPHATIC);
        }

        IAtomContainer searchQuery = prepare(query);
        IAtomContainer searchTarget = prepare(target);
        var search = org.openscience.cdk.isomorphism.MCS.find(searchQuery)
                .withMatching(matching.toArray(Expr.Type[]::new))
                .withTimeout(timeoutMillis, TimeUnit.MILLISECONDS);
        if (options.connectivity == MCS.Connectivity.Fragments) {
            search = search.withDisconnected(1);
        }
        var result = search.searchAll(searchTarget, MAX_MATCHES);
        complete = result.complete() && !Thread.currentThread().isInterrupted();
        for (int[] indices : result.mappings()) {
            AtomAtomMapping mapping = toMapping(query, target, atomMatcher, indices);
            if (mapping != null && !mapping.isEmpty()) {
                getMCSList().add(mapping);
            }
        }
    }

    private IAtomContainer prepare(IAtomContainer molecule) throws CDKException {
        IAtomContainer copy = normalizeForSearch(molecule);
        for (IAtom atom : copy.atoms()) {
            if (atom.getFormalCharge() == null) {
                atom.setFormalCharge(0);
            }
        }
        return copy;
    }

    private static AtomAtomMapping toMapping(IAtomContainer query, IAtomContainer target,
            AtomMatcher matcher, int[] indices) {
        if (indices.length != query.getAtomCount()) {
            return null;
        }
        AtomAtomMapping mapping = new AtomAtomMapping(query, target);
        boolean[] seenTargets = new boolean[target.getAtomCount()];
        for (int queryIndex = 0; queryIndex < indices.length; queryIndex++) {
            int targetIndex = indices[queryIndex];
            if (targetIndex == -1) {
                continue;
            }
            if (targetIndex < 0 || targetIndex >= seenTargets.length || seenTargets[targetIndex]) {
                return null;
            }
            IAtom queryAtom = query.getAtom(queryIndex);
            IAtom targetAtom = target.getAtom(targetIndex);
            if (!Objects.equals(queryAtom.getAtomicNumber(), targetAtom.getAtomicNumber())
                    || !Objects.equals(queryAtom.getMassNumber(), targetAtom.getMassNumber())
                    || !matcher.matches(queryAtom, targetAtom)) {
                return null;
            }
            seenTargets[targetIndex] = true;
            mapping.put(queryAtom, targetAtom);
        }
        return mapping;
    }

    @Override
    public boolean isSearchComplete() {
        return complete;
    }
}
