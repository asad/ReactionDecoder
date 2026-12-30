/*
 * Copyright (C) 2007-2026 Syed Asad Rahman <info@bioinceptionlabs.com>.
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
package com.bioinceptionlabs.reactionblast.api;

import java.util.ArrayDeque;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.HashSet;
import java.util.Map;
import java.util.Objects;
import static org.openscience.cdk.interfaces.IChemObject.MAPPED;
import org.openscience.cdk.aromaticity.Kekulization;
import org.openscience.cdk.exception.CDKException;
import org.openscience.cdk.graph.ConnectivityChecker;
import org.openscience.cdk.graph.Cycles;
import org.openscience.cdk.interfaces.IAtom;
import org.openscience.cdk.interfaces.IAtomContainer;
import org.openscience.cdk.interfaces.IAtomContainerSet;
import org.openscience.cdk.interfaces.IBond;
import org.openscience.cdk.interfaces.IMapping;
import org.openscience.cdk.interfaces.IReaction;
import org.openscience.cdk.silent.SilentChemObjectBuilder;
import org.openscience.cdk.smiles.SmilesParser;
import org.openscience.cdk.tools.manipulator.ReactionManipulator;
import com.bioinceptionlabs.reactionblast.mechanism.BondChangeCalculator;
import com.bioinceptionlabs.reactionblast.tools.StandardizeReaction;

/** Interpret explicit aromatic bonds without imposing a particular ring orientation. */
final class AromaticMapping {

    private AromaticMapping() {}

    static boolean assignOrders(IReaction reaction, String smiles) throws CDKException {
        boolean bracket = false;
        for (int i = 0; i < smiles.length(); i++) {
            char token = smiles.charAt(i);
            if (Character.isWhitespace(token)) break;
            if (token == '[') bracket = true;
            if (token == ']') bracket = false;
            if (!bracket && token == ':') return kekulize(reaction);
        }
        return false;
    }

    private static boolean kekulize(IReaction reaction) throws CDKException {
        boolean changed = false;
        for (var molecule : ReactionManipulator.getAllAtomContainers(reaction)) {
            var singles = new ArrayList<IBond>();
            for (IBond bond : molecule.bonds()) {
                if (bond.isAromatic() && bond.getOrder() == IBond.Order.SINGLE) singles.add(bond);
            }
            if (singles.isEmpty()) continue;
            Kekulization.kekulize(molecule);
            for (IBond bond : singles) {
                if (bond.getOrder() == IBond.Order.DOUBLE) changed = true;
            }
        }
        return changed;
    }

    /**
     * Keep the first complete embedding when no alternative can preserve more bonds
     * or bond orders. A connected molecule spanning k components on the other side
     * must have at least k - 1 bonds between components. Those bonds cannot survive.
     */
    static boolean preservesMaximumBonds(IReaction mapped) {
        var left = mapped.getReactants();
        var right = mapped.getProducts();
        int reactants = atomCount(left);
        int products = atomCount(right);
        if (reactants <= 0 || products <= 0 || mapped.getMappingCount() != Math.min(reactants, products)) {
            return false;
        }
        var smaller = reactants <= products ? left : right;
        var larger = reactants <= products ? right : left;
        int largest = 0;
        for (var molecule : larger.atomContainers()) {
            largest = Math.max(largest, molecule.getAtomCount());
        }
        int limit = 0;
        for (var molecule : smaller.atomContainers()) {
            if (!ConnectivityChecker.isConnected(molecule)) return false;
            limit += molecule.getBondCount() - (molecule.getAtomCount() - 1) / largest;
        }
        var pairs = new HashMap<IAtom, IAtom>();
        var used = new HashSet<IAtom>();
        for (var mapping : mapped.mappings()) {
            IAtom from = (IAtom) mapping.getChemObject(0);
            IAtom to = (IAtom) mapping.getChemObject(1);
            if (!from.getSymbol().equals(to.getSymbol())
                    || !Objects.equals(from.getMassNumber(), to.getMassNumber())
                    || pairs.put(from, to) != null || !used.add(to)) return false;
        }
        Score score = score(pairs);
        return score.bonds == limit && score.orders == limit;
    }

    private static int atomCount(IAtomContainerSet side) {
        int count = 0;
        for (var molecule : side.atomContainers()) {
            if (molecule.isEmpty() || side.getMultiplier(molecule) != 1.0) return -1;
            for (IAtom atom : molecule.atoms()) {
                if ("H".equals(atom.getSymbol())) return -1;
                count++;
            }
        }
        return count;
    }

    /** Compare both assignments on the same fresh reaction, before annotating any bond changes. */
    static BondChangeCalculator compare(IReaction explicit, IReaction aromatic, String smiles,
            boolean generate2D) throws Exception {
        Map<String, String> first = partners(explicit);
        Map<String, String> second = partners(aromatic);
        if (first.equals(second)) return null;

        IReaction input = new SmilesParser(SilentChemObjectBuilder.getInstance()).parseReactionSmiles(smiles);
        input.setID(explicit.getID());
        kekulize(input);
        IReaction clean = new StandardizeReaction().standardize(input);
        if (!sameParticipants(clean, explicit) || !sameParticipants(clean, aromatic)) return null;
        Map<String, IAtom> left = index(clean.getReactants());
        Map<String, IAtom> right = index(clean.getProducts());
        Map<IAtom, IAtom> current = resolve(first, left, right);
        Map<IAtom, IAtom> other = resolve(second, left, right);
        if (!better(current, other)) return null;

        if (clean.getAgents() != null) {
            for (var agent : clean.getAgents().atomContainers()) {
                for (IAtom atom : agent.atoms()) {
                    atom.setMapIdx(0);
                    atom.setFlag(MAPPED, false);
                }
            }
        }
        int label = 1;
        for (var molecule : clean.getReactants().atomContainers()) {
            for (IAtom atom : molecule.atoms()) {
                IAtom partner = other.get(atom);
                if (partner == null) continue;
                atom.setFlag(MAPPED, true);
                partner.setFlag(MAPPED, true);
                mark(atom, label);
                mark(partner, label++);
                clean.addMapping(clean.getBuilder().newInstance(IMapping.class, atom, partner));
            }
        }
        for (var side : new IAtomContainerSet[]{clean.getReactants(), clean.getProducts()}) {
            for (var molecule : side.atomContainers()) {
                for (IAtom atom : molecule.atoms()) {
                    if (atom.getMapIdx() == 0) mark(atom, label++);
                }
            }
        }
        clean.setFlag(MAPPED, true);
        BondChangeCalculator changes = new BondChangeCalculator(clean);
        changes.computeBondChanges(generate2D, false);
        return changes;
    }

    private static void mark(IAtom atom, int number) {
        atom.setID(Integer.toString(number));
        atom.setMapIdx(number);
    }

    private static String position(IAtom atom) {
        return Objects.requireNonNull(atom.getProperty(StandardizeReaction.SOURCE_ATOM_ID));
    }

    private static Map<String, String> partners(IReaction reaction) {
        Map<String, String> pairs = new HashMap<>();
        for (IMapping mapping : reaction.mappings()) {
            String from = position((IAtom) mapping.getChemObject(0));
            String to = position((IAtom) mapping.getChemObject(1));
            if (pairs.put(from, to) != null) throw new IllegalArgumentException("Repeated reactant");
        }
        return pairs;
    }

    private static boolean sameParticipants(IReaction expected, IReaction actual) {
        return inventory(expected.getReactants()).equals(inventory(actual.getReactants()))
                && inventory(expected.getProducts()).equals(inventory(actual.getProducts()))
                && inventory(expected.getAgents()).equals(inventory(actual.getAgents()));
    }

    private static Map<String, String> inventory(IAtomContainerSet side) {
        Map<String, String> atoms = new HashMap<>();
        if (side == null) return atoms;
        for (var molecule : side.atomContainers()) {
            if (side.getMultiplier(molecule) != 1.0) throw new IllegalArgumentException("Repeated component");
            for (IAtom atom : molecule.atoms()) {
                String identity = atom.getSymbol() + "/" + atom.getMassNumber();
                if (atoms.put(position(atom), identity) != null) throw new IllegalArgumentException("Duplicate atom");
            }
        }
        return atoms;
    }

    private static Map<String, IAtom> index(IAtomContainerSet side) {
        Map<String, IAtom> atoms = new HashMap<>();
        for (var molecule : side.atomContainers()) {
            for (IAtom atom : molecule.atoms()) {
                atom.setFlag(MAPPED, false);
                atom.setMapIdx(0);
                if (atoms.put(position(atom), atom) != null) throw new IllegalArgumentException("Duplicate atom");
            }
        }
        return atoms;
    }

    private static Map<IAtom, IAtom> resolve(Map<String, String> pairs,
            Map<String, IAtom> left, Map<String, IAtom> right) {
        Map<IAtom, IAtom> result = new HashMap<>();
        var used = new HashSet<IAtom>();
        for (var entry : pairs.entrySet()) {
            IAtom from = left.get(entry.getKey());
            IAtom to = right.get(entry.getValue());
            if (from == null || to == null || !used.add(to)
                    || !from.getSymbol().equals(to.getSymbol())
                    || !Objects.equals(from.getMassNumber(), to.getMassNumber())) {
                throw new IllegalArgumentException("Incompatible atom pair");
            }
            result.put(from, to);
        }
        return result;
    }

    private static boolean better(Map<IAtom, IAtom> first, Map<IAtom, IAtom> second) {
        long firstHeavy = first.keySet().stream().filter(atom -> !"H".equals(atom.getSymbol())).count();
        long secondHeavy = second.keySet().stream().filter(atom -> !"H".equals(atom.getSymbol())).count();
        if (firstHeavy != secondHeavy) return secondHeavy > firstHeavy;
        if (first.size() != second.size()) return second.size() > first.size();
        var a = score(first);
        var b = score(second);
        if (a.bonds != b.bonds) return b.bonds > a.bonds;
        if (a.orders != b.orders) return b.orders > a.orders;
        if (a.degreeChanges != b.degreeChanges) return b.degreeChanges < a.degreeChanges;
        return ringPermutation(first, second);
    }

    /**
     * A choice of alternating double bonds must not orient a ring on a tie.
     * Keep the original orientation only for permutations within individual
     * aromatic systems of one product. Do not move an atom between aromatic systems,
     * exchange reactant components or reassign a stereochemical feature.
     */
    private static boolean ringPermutation(Map<IAtom, IAtom> first, Map<IAtom, IAtom> second) {
        if (!first.keySet().equals(second.keySet())) return false;
        Map<IAtom, IAtom> previous = new HashMap<>();
        first.forEach((from, to) -> previous.put(to, from));
        IAtomContainer product = null;
        var checked = new HashSet<IAtomContainer>();
        for (var pair : second.entrySet()) {
            IAtom from = pair.getKey();
            IAtom to = pair.getValue();
            IAtom old = previous.get(to);
            if (from.equals(old)) continue;
            if (product == null) product = to.getContainer();
            if (old == null || to.getContainer() != product
                    || old.getContainer() != from.getContainer()
                    || stereoAtom(from) || stereoAtom(to)
                    || !sameAromaticSystem(to, first.get(from))) return false;
            if (!preservesNeighbours(from, first) || !preservesNeighbours(from, second)) return false;
            if (checked.add(from.getContainer())) Cycles.markRingAtomsAndBonds(from.getContainer());
            if ((from.isInRing() || old.isInRing()) && !sameAromaticSystem(from, old)) return false;
        }
        return product != null;
    }

    /** A rotation or reflection must preserve the original aromatic edges. */
    private static boolean preservesNeighbours(IAtom from, Map<IAtom, IAtom> pairs) {
        for (IBond bond : from.bonds()) {
            if (!bond.isAromatic()) continue;
            IAtom to = pairs.get(bond.getOther(from));
            if (to == null) return false;
            IBond mapped = pairs.get(from).getBond(to);
            if (mapped == null || !mapped.isAromatic()) return false;
        }
        return true;
    }

    private static boolean stereoAtom(IAtom atom) {
        for (var stereo : atom.getContainer().stereoElements()) {
            if (stereo.contains(atom)) return true;
        }
        return false;
    }

    private static boolean sameAromaticSystem(IAtom start, IAtom target) {
        if (!start.isAromatic() || !target.isAromatic()) return false;
        var visited = new HashSet<IAtom>();
        var queue = new ArrayDeque<IAtom>();
        queue.add(start);
        while (!queue.isEmpty()) {
            IAtom atom = queue.remove();
            if (atom.equals(target)) return true;
            if (!visited.add(atom)) continue;
            for (IBond bond : atom.bonds()) {
                if (bond.isAromatic()) queue.add(bond.getOther(atom));
            }
        }
        return false;
    }

    private record Score(int bonds, int orders, int degreeChanges) {}

    private static Score score(Map<IAtom, IAtom> pairs) {
        int bonds = 0, orders = 0, degreeChanges = 0;
        for (var pair : pairs.entrySet()) {
            IAtom from = pair.getKey(), to = pair.getValue();
            degreeChanges += Math.abs(from.getBondCount() - to.getBondCount());
            for (IBond before : from.bonds()) {
                if (!before.getBegin().equals(from)) continue;
                IAtom neighbour = pairs.get(before.getEnd());
                if (neighbour == null) continue;
                IBond after = to.getBond(neighbour);
                if (after == null) continue;
                bonds++;
                if (before.isAromatic() && after.isAromatic()
                        || !before.isAromatic() && !after.isAromatic()
                        && before.getOrder() == after.getOrder()) orders++;
            }
        }
        return new Score(bonds, orders, degreeChanges);
    }
}
