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

import com.bioinception.smsd.core.ChemOptions;
import com.bioinception.smsd.core.SearchResult;
import java.util.ArrayList;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.concurrent.TimeUnit;
import java.util.logging.Level;
import org.openscience.cdk.AtomRef;
import org.openscience.cdk.BondRef;
import org.openscience.cdk.exception.CDKException;
import org.openscience.cdk.interfaces.IAtom;
import org.openscience.cdk.interfaces.IAtomContainer;
import org.openscience.cdk.interfaces.IBond;
import org.openscience.cdk.isomorphism.VentoFoggia;
import org.openscience.cdk.isomorphism.matchers.IQueryAtom;
import org.openscience.cdk.isomorphism.matchers.IQueryAtomContainer;
import org.openscience.cdk.isomorphism.matchers.IQueryBond;
import org.openscience.cdk.smarts.SmartsPattern;
import org.openscience.cdk.tools.ILoggingTool;
import org.openscience.cdk.tools.LoggingToolFactory;
import org.openscience.smsd.AtomBondMatcher.AtomMatcher;
import org.openscience.smsd.AtomBondMatcher.BondMatcher;

/**
 * Adapts substructure searches to the reaction mapper's atom mapping API.
 *
 * @author Syed Asad Rahman <asad.rahman@bioinceptionlabs.com>
 */
public final class Substructure extends BaseMapping {

    private static final ILoggingTool LOGGER
            = LoggingToolFactory.createLoggingTool(Substructure.class);
    private int vfMappingSize = -1;
    private final int maxMatches;
    private final long timeoutMs;
    private SubstructureResult lastSearchResult;

    /**
     * Constructor for VF Substructure Algorithm.
     *
     * @param query query molecule
     * @param target target molecule
     * @param am atom matcher
     * @param bm bond matcher
     * @param findAllSubgraph report all subgraphs
     * @throws CDKException
     */
    public Substructure(
            IAtomContainer query,
            IAtomContainer target,
            AtomMatcher am,
            BondMatcher bm,
            boolean findAllSubgraph) throws CDKException {
        this(query, target, am, bm, findAllSubgraph, findAllSubgraph ? 10 : 1, 30_000L);
    }

    /**
     * Constructor for VF Substructure Algorithm with explicit enumeration flags.
     *
     * @param query query molecule
     * @param target target molecule
     * @param am atom matcher
     * @param bm bond matcher
     * @param findAllSubgraph report all subgraphs
     * @param maxMatches maximum number of mappings to enumerate
     * @param timeoutMs timeout in milliseconds
     * @throws CDKException
     */
    public Substructure(
            IAtomContainer query,
            IAtomContainer target,
            AtomMatcher am,
            BondMatcher bm,
            boolean findAllSubgraph,
            int maxMatches,
            long timeoutMs) throws CDKException {
        super(query, target, am, bm);
        this.maxMatches = Math.max(1, maxMatches);
        this.timeoutMs = timeoutMs > 0 ? timeoutMs : 30_000L;
        super.setSubgraph(findSubgraphs(findAllSubgraph));
    }

    /**
     * Constructor for IQueryAtomContainer.
     *
     * @param query query container
     * @param target target molecule
     * @param am atom matcher
     * @param bm bond matcher
     * @param findAllSubgraphFlag report all subgraphs
     * @throws CDKException
     */
    public Substructure(
            IQueryAtomContainer query,
            IAtomContainer target,
            AtomMatcher am,
            BondMatcher bm,
            boolean findAllSubgraphFlag) throws CDKException {
        this(query, target, am, bm, findAllSubgraphFlag, findAllSubgraphFlag ? 10 : 1, 30_000L);
    }

    /**
     * Constructor for IQueryAtomContainer with explicit enumeration flags.
     *
     * @param query query container
     * @param target target molecule
     * @param am atom matcher
     * @param bm bond matcher
     * @param findAllSubgraphFlag report all subgraphs
     * @param maxMatches maximum number of mappings to enumerate
     * @param timeoutMs timeout in milliseconds
     * @throws CDKException
     */
    public Substructure(
            IQueryAtomContainer query,
            IAtomContainer target,
            AtomMatcher am,
            BondMatcher bm,
            boolean findAllSubgraphFlag,
            int maxMatches,
            long timeoutMs) throws CDKException {
        super(query, target, am, bm);
        this.maxMatches = Math.max(1, maxMatches);
        this.timeoutMs = timeoutMs > 0 ? timeoutMs : 30_000L;
        super.setSubgraph(findSubgraphs(findAllSubgraphFlag));
    }

    /**
     * Constructor for IQueryAtomContainer with default matchers.
     *
     * @param query query container
     * @param target target molecule
     * @param findAllSubgraphFlag report all subgraphs
     * @throws CDKException
     */
    public Substructure(
            IQueryAtomContainer query,
            IAtomContainer target,
            boolean findAllSubgraphFlag) throws CDKException {
        this(query, target, findAllSubgraphFlag, findAllSubgraphFlag ? 10 : 1, 30_000L);
    }

    /**
     * Constructor for IQueryAtomContainer with default matchers and explicit
     * subgraph enumeration flags.
     *
     * @param query query container
     * @param target target molecule
     * @param findAllSubgraphFlag report all subgraphs
     * @param maxMatches maximum number of mappings to enumerate
     * @param timeoutMs timeout in milliseconds
     * @throws CDKException
     */
    public Substructure(
            IQueryAtomContainer query,
            IAtomContainer target,
            boolean findAllSubgraphFlag,
            int maxMatches,
            long timeoutMs) throws CDKException {
        super(query, target, AtomMatcher.forQuery(), BondMatcher.forQuery());
        this.maxMatches = Math.max(1, maxMatches);
        this.timeoutMs = timeoutMs > 0 ? timeoutMs : 30_000L;
        super.setSubgraph(findSubgraphs(findAllSubgraphFlag));
    }

    private boolean findSubgraphs(boolean findAllMatches) throws CDKException {
        if (getTarget() == null || getQuery() == null) {
            throw new CDKException("Query or Target molecule is not initialized (NULL)");
        }

        if (getQuery().getAtomCount() > getTarget().getAtomCount()) {
            return false;
        }

        if (!(getQuery() instanceof IQueryAtomContainer)
                && expectedMaxGraphmatch(getQuery(), getTarget()) == 1) {
            return singleMapping();
        }

        try {
            IAtomContainer searchQuery = normalizeForSearch(getQuery());
            IAtomContainer searchTarget = normalizeForSearch(getTarget());
            ChemOptions chemOptions = buildChemOptions();
            int limit = findAllMatches ? maxMatches : 1;
            lastSearchResult = search(searchQuery, searchTarget, chemOptions, limit, timeoutMs);
            for (Map<Integer, Integer> mapping : lastSearchResult.mappings()) {
                AtomAtomMapping aam = convertMapping(getQuery(), getTarget(), mapping);
                if (!aam.isEmpty() && aam.getCount() >= vfMappingSize) {
                    if (aam.getCount() > vfMappingSize) {
                        vfMappingSize = aam.getCount();
                        getMCSList().clear();
                    }
                    if (!hasMap(aam, getMCSList())) {
                        getMCSList().add(aam);
                    }
                }
            }
            return !getMCSList().isEmpty();
        } catch (Exception e) {
            LOGGER.error(Level.SEVERE, "Error in SMSD substructure search", e);
            throw new CDKException("Substructure search failed: " + e.getMessage(), e);
        }
    }

    static SubstructureResult search(IAtomContainer query, IAtomContainer target, ChemOptions chemistry,
            int limit, long timeoutMillis) {
        if (query instanceof IQueryAtomContainer) {
            return searchQuery(query, target, limit, timeoutMillis);
        }

        var options = new com.bioinception.smsd.core.Substructure.Options();
        options.chemistry = chemistry;
        options.timeoutMillis = timeoutMillis;
        SearchResult result = com.bioinception.smsd.core.Substructure.find(query)
                .withOptions(options).matchAll(target, limit);
        return new SubstructureResult(
                result.matches().stream().map(SearchResult.Match::atomMapping).toList(), result.status());
    }

    /**
     * Retain CDK query predicates and atom positions when a caller supplies a parsed query.
     */
    private static SubstructureResult searchQuery(IAtomContainer query, IAtomContainer target,
            int limit, long timeoutMillis) {
        long start = System.nanoTime();
        long timeout = TimeUnit.MILLISECONDS.toNanos(timeoutMillis);
        var atoms = new org.openscience.cdk.isomorphism.AtomMatcher() {
            @Override
            public boolean matches(IAtom queryAtom, IAtom targetAtom) {
                checkSearchTime(start, timeout);
                return ((IQueryAtom) AtomRef.deref(queryAtom)).matches(targetAtom);
            }
        };
        var bonds = new org.openscience.cdk.isomorphism.BondMatcher() {
            @Override
            public boolean matches(IBond queryBond, IBond targetBond) {
                checkSearchTime(start, timeout);
                return ((IQueryBond) BondRef.deref(queryBond)).matches(targetBond);
            }
        };
        List<Map<Integer, Integer>> mappings = new ArrayList<>();
        try {
            checkSearchTime(start, timeout);
            SmartsPattern.prepare(target);
            var matches = VentoFoggia.findSubstructure(query, atoms, bonds)
                    .matchAll(target).uniqueAtoms().iterator();
            while (mappings.size() < limit && matches.hasNext()) {
                checkSearchTime(start, timeout);
                int[] match = matches.next();
                Map<Integer, Integer> mapping = new LinkedHashMap<>();
                for (int queryAtom = 0; queryAtom < match.length; queryAtom++) {
                    mapping.put(queryAtom, match[queryAtom]);
                }
                mappings.add(Map.copyOf(mapping));
            }
            checkSearchTime(start, timeout);
            return new SubstructureResult(mappings, mappings.size() == limit
                    ? SearchResult.Status.LimitReached : SearchResult.Status.Completed);
        } catch (SearchStopped stop) {
            return new SubstructureResult(mappings, stop.status);
        }
    }

    private static void checkSearchTime(long start, long timeout) {
        if (Thread.currentThread().isInterrupted()) {
            throw new SearchStopped(SearchResult.Status.Cancelled);
        }
        if (System.nanoTime() - start >= timeout) {
            throw new SearchStopped(SearchResult.Status.TimedOut);
        }
    }

    private static final class SearchStopped extends RuntimeException {
        private final SearchResult.Status status;

        private SearchStopped(SearchResult.Status status) {
            this.status = status;
        }
    }

    private AtomAtomMapping convertMapping(IAtomContainer query, IAtomContainer target,
            Map<Integer, Integer> indexMapping) {
        AtomAtomMapping aam = new AtomAtomMapping(query, target);
        for (Map.Entry<Integer, Integer> entry : indexMapping.entrySet()) {
            int qIdx = entry.getKey();
            int tIdx = entry.getValue();
            if (qIdx >= 0 && qIdx < query.getAtomCount()
                    && tIdx >= 0 && tIdx < target.getAtomCount()) {
                IAtom qAtom = query.getAtom(qIdx);
                IAtom tAtom = target.getAtom(tIdx);
                if (qAtom != null && tAtom != null) {
                    aam.put(qAtom, tAtom);
                }
            }
        }
        return aam;
    }

    private boolean hasMap(AtomAtomMapping map, List<AtomAtomMapping> mapGlobal) {
        return mapGlobal.stream().anyMatch(test -> test.equals(map));
    }

    public SubstructureResult getLastSearchResult() {
        return lastSearchResult;
    }

    /**
     * Atom correspondences and the status of the most recent substructure search.
     */
    public record SubstructureResult(List<Map<Integer, Integer>> mappings, SearchResult.Status status) {
        public SubstructureResult {
            mappings = List.copyOf(mappings);
        }

        public boolean exists() {
            return !mappings.isEmpty();
        }
    }

    private boolean singleMapping() {
        IAtomContainer query = getQuery();
        IAtomContainer target = getTarget();
        for (IAtom qAtom : query.atoms()) {
            for (IAtom tAtom : target.atoms()) {
                if (AtomMatcher.matchSymbol(qAtom, tAtom)) {
                    AtomAtomMapping aam = new AtomAtomMapping(query, target);
                    aam.put(qAtom, tAtom);
                    getMCSList().add(aam);
                    return true;
                }
            }
        }
        return false;
    }
}
