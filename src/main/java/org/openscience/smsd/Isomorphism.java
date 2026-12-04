/*
 * Copyright (C) 2009-2020  Syed Asad Rahman <asad.rahman@bioinceptionlabs.com>
 *
 * Contact: cdk-devel@lists.sourceforge.net
 *
 * This program is free software; you can redistribute it and/or
 * modify it under the terms of the GNU Lesser General Public License
 * as published by the Free Software Foundation; either version 2.1
 * of the License, or (at your option) any later version.
 * All we ask is that proper credit is given for our work, which includes
 * - but is not limited to - adding the above copyright notice to the beginning
 * of your source code files, and to any copyright notice that you may distribute
 * with programs based on this work.
 *
 * This program is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU Lesser General Public License for more details.
 *
 * You should have received a copy of the GNU Lesser General Public License
 * along with this program; if not, write to the Free Software
 * Foundation, Inc., 51 Franklin St, Fifth Floor, Boston, MA 02110-1301 USA.
 */
package org.openscience.smsd;

import com.bioinception.smsd.core.MCS;
import java.io.Serializable;
import java.util.Map;
import java.util.concurrent.TimeUnit;
import java.util.logging.Level;
import org.openscience.cdk.BondRef;
import org.openscience.cdk.exception.CDKException;
import org.openscience.cdk.interfaces.IAtom;
import org.openscience.cdk.interfaces.IAtomContainer;
import org.openscience.cdk.isomorphism.matchers.IQueryAtomContainer;
import org.openscience.cdk.smarts.SmartsPattern;
import org.openscience.cdk.tools.ILoggingTool;
import org.openscience.cdk.tools.LoggingToolFactory;
import org.openscience.smsd.AtomBondMatcher.AtomMatcher;
import org.openscience.smsd.AtomBondMatcher.BondMatcher;

/**
 * Finds maximum common substructures using SMSD. Parsed query predicates use
 * CDK, whose connected search allows extra bonds outside the common substructure.
 *
 * @author Syed Asad Rahman <asad.rahman@bioinceptionlabs.com>
 */
public final class Isomorphism extends BaseMapping implements Serializable {

    private static final ILoggingTool LOGGER
            = LoggingToolFactory.createLoggingTool(Isomorphism.class);
    static final long serialVersionUID = 0x24845e5c5ae877L;
    private final MCS.Options mcsOptions;
    private boolean searchComplete = true;
    private boolean subgraph;

    /**
     * Initialize query and target molecules and perform MCS search.
     *
     * @param query query mol
     * @param target target mol
     * @param algorithmType algorithm selection (retained for compatibility)
     * @param am atom matcher
     * @param bm bond matcher
     * @throws CDKException
     */
    public Isomorphism(
            IAtomContainer query,
            IAtomContainer target,
            Algorithm algorithmType,
            AtomMatcher am, BondMatcher bm) throws CDKException {
        this(query, target, algorithmType, am, bm, null);
    }

    /**
     * Initialize query and target molecules with explicit MCS search options.
     *
     * @param query query mol
     * @param target target mol
     * @param algorithmType legacy algorithm selector kept for source compatibility
     * @param am atom matcher
     * @param bm bond matcher
     * @param mcsOptions MCS objective, connectivity and search limits
     * @throws CDKException
     */
    public Isomorphism(
            IAtomContainer query,
            IAtomContainer target,
            Algorithm algorithmType,
            AtomMatcher am,
            BondMatcher bm,
            MCS.Options mcsOptions) throws CDKException {
        super(query, target, am, bm);
        this.mcsOptions = buildMcsOptions(mcsOptions);
        mcsBuilder(super.getQuery(), super.getTarget());
        super.setSubgraph(isSubgraph());
    }

    /**
     * Initialize with IQueryAtomContainer.
     *
     * @param query query mol
     * @param target target mol
     * @param algorithmType algorithm selection
     * @throws CDKException
     */
    public Isomorphism(
            IQueryAtomContainer query,
            IAtomContainer target,
            Algorithm algorithmType) throws CDKException {
        this(query, target, algorithmType, null);
    }

    /**
     * Initialize query/target search with explicit MCS search options.
     *
     * @param query query mol
     * @param target target mol
     * @param algorithmType legacy algorithm selector kept for source compatibility
     * @param mcsOptions MCS objective, connectivity and search limits
     * @throws CDKException
     */
    public Isomorphism(
            IQueryAtomContainer query,
            IAtomContainer target,
            Algorithm algorithmType,
            MCS.Options mcsOptions) throws CDKException {
        super(query, target, AtomMatcher.forQuery(), BondMatcher.forQuery());
        this.mcsOptions = buildMcsOptions(mcsOptions);
        mcsBuilder(super.getQuery(), super.getTarget());
        super.setSubgraph(isSubgraph());
    }

    private void mcsBuilder(IAtomContainer query, IAtomContainer target) throws CDKException {
        if (mcsOptions.timeoutMillis == 0 || Thread.currentThread().isInterrupted()
                || (mcsOptions.cancellation != null && mcsOptions.cancellation.getAsBoolean())) {
            searchComplete = false;
            return;
        }
        if (query.getAtomCount() == 0 || target.getAtomCount() == 0) {
            return;
        }
        if (!(query instanceof IQueryAtomContainer)
                && (query.getAtomCount() == 1 || target.getAtomCount() == 1)) {
            singleAtomMapping(query, target);
            return;
        }

        IAtomContainer searchQuery = normalizeForSearch(query);
        IAtomContainer searchTarget = normalizeForSearch(target);
        try {
            if (query instanceof IQueryAtomContainer) {
                searchQueryPredicates(query, target, searchTarget);
                return;
            }
            var result = MCS.find(searchQuery).withOptions(mcsOptions).match(searchTarget);
            searchComplete = result.complete() && result.optimal();
            if (result.found()) {
                var match = result.matches().getFirst();
                addMapping(query, target, match.atomMapping());
                subgraph = match.atomCount() == query.getAtomCount()
                        && match.bondCount() == query.getBondCount();
            }
        } catch (RuntimeException e) {
            LOGGER.error(Level.SEVERE, "MCS search failed", e);
            throw new CDKException("MCS search failed: " + e.getMessage(), e);
        }
    }

    private void searchQueryPredicates(IAtomContainer query, IAtomContainer target,
            IAtomContainer searchTarget) throws CDKException {
        boolean disconnected = mcsOptions.connectivity == MCS.Connectivity.Fragments;
        if ((mcsOptions.objective == MCS.Objective.MCES) != disconnected
                || mcsOptions.atomWeights != null || mcsOptions.nodeLimit > 0
                || mcsOptions.cancellation != null || !mcsOptions.excludedTargetAtoms.isEmpty()
                || mcsOptions.maxFragments != Integer.MAX_VALUE
                || (!disconnected && mcsOptions.minFragmentAtoms != 1)) {
            throw new CDKException("The requested options are unavailable for an MCS with query predicates");
        }

        SmartsPattern.prepare(searchTarget);
        var search = org.openscience.cdk.isomorphism.MCS.find(query)
                .withTimeout(mcsOptions.timeoutMillis, TimeUnit.MILLISECONDS);
        if (disconnected) {
            search = search.withDisconnected(mcsOptions.minFragmentAtoms);
        }
        var result = search.search(searchTarget);
        searchComplete = result.complete();
        int[] indices = result.mapping();
        if (indices.length == 0) {
            return;
        }

        AtomAtomMapping mapping = new AtomAtomMapping(query, target);
        for (int queryIndex = 0; queryIndex < indices.length; queryIndex++) {
            if (indices[queryIndex] >= 0) {
                mapping.put(query.getAtom(queryIndex), target.getAtom(indices[queryIndex]));
            }
        }
        if (!mapping.isEmpty()) {
            getMCSList().add(mapping);
            subgraph = mapping.getCount() == query.getAtomCount()
                    && queryBondsMatch(query, searchTarget, indices);
        }
    }

    private boolean queryBondsMatch(IAtomContainer query, IAtomContainer target, int[] indices) {
        for (var queryBond : query.bonds()) {
            int first = indices[query.indexOf(queryBond.getBegin())];
            int second = indices[query.indexOf(queryBond.getEnd())];
            var targetBond = target.getBond(target.getAtom(first), target.getAtom(second));
            if (targetBond == null || !bondMatcher.matches(BondRef.deref(queryBond), targetBond)) {
                return false;
            }
        }
        return true;
    }

    private void addMapping(IAtomContainer query, IAtomContainer target, Map<Integer, Integer> indices) {
        AtomAtomMapping mapping = new AtomAtomMapping(query, target);
        indices.forEach((queryIndex, targetIndex) ->
                mapping.put(query.getAtom(queryIndex), target.getAtom(targetIndex)));
        if (!mapping.isEmpty()) {
            getMCSList().add(mapping);
        }
    }

    private void singleAtomMapping(IAtomContainer query, IAtomContainer target) {
        if (mcsOptions.minFragmentAtoms > 1) {
            return;
        }
        for (IAtom queryAtom : query.atoms()) {
            for (int targetIndex = 0; targetIndex < target.getAtomCount(); targetIndex++) {
                if (mcsOptions.excludedTargetAtoms.contains(targetIndex)) {
                    continue;
                }
                IAtom targetAtom = target.getAtom(targetIndex);
                if (atomMatcher != null ? atomMatcher.matches(queryAtom, targetAtom)
                        : AtomMatcher.matchSymbol(queryAtom, targetAtom)) {
                    AtomAtomMapping mapping = new AtomAtomMapping(query, target);
                    mapping.put(queryAtom, targetAtom);
                    getMCSList().add(mapping);
                }
            }
        }
        subgraph = query.getAtomCount() == 1 && getMappingCount() > 0;
    }

    @Override
    public boolean isSubgraph() {
        return subgraph && getMappingCount() > 0;
    }

    @Override
    public boolean isSearchComplete() {
        return searchComplete;
    }

}
