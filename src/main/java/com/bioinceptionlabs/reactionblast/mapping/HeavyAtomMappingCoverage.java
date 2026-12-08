/*
 * Copyright (c) 2026. BioInception Labs Pvt. Ltd.
 */
package com.bioinceptionlabs.reactionblast.mapping;

import java.util.IdentityHashMap;
import java.util.Objects;
import java.util.Set;
import org.openscience.cdk.AtomRef;
import org.openscience.cdk.interfaces.IAtom;
import org.openscience.cdk.interfaces.IAtomContainer;
import org.openscience.cdk.interfaces.IAtomContainerSet;
import org.openscience.cdk.interfaces.IMapping;
import org.openscience.cdk.interfaces.IReaction;

import static java.util.Collections.newSetFromMap;

/** Coverage by actual one-to-one heavy-atom pairs in a reaction. */
public record HeavyAtomMappingCoverage(int reactantAtoms, int productAtoms, int mappedAtoms, boolean valid) {

    /** Counts cross-side pairs with matching elements and isotopes. */
    public static HeavyAtomMappingCoverage measure(IReaction reaction) {
        if (reaction == null) {
            return new HeavyAtomMappingCoverage(0, 0, 0, false);
        }
        Set<IAtom> reactants = heavyAtoms(reaction.getReactants());
        Set<IAtom> products = heavyAtoms(reaction.getProducts());
        int reactantCount = reactants.size();
        int productCount = products.size();
        for (IMapping pair : reaction.mappings()) {
            if (!(pair.getChemObject(0) instanceof IAtom reactantAtom)
                    || !(pair.getChemObject(1) instanceof IAtom productAtom)
                    || !Objects.equals(reactantAtom.getAtomicNumber(), productAtom.getAtomicNumber())
                    || !Objects.equals(reactantAtom.getSymbol(), productAtom.getSymbol())
                    || !Objects.equals(reactantAtom.getMassNumber(), productAtom.getMassNumber())) {
                return new HeavyAtomMappingCoverage(reactantCount, productCount, 0, false);
            }
            if (!Objects.equals(reactantAtom.getAtomicNumber(), 1)
                    && (!reactants.remove(AtomRef.deref(reactantAtom))
                    || !products.remove(AtomRef.deref(productAtom)))) {
                return new HeavyAtomMappingCoverage(reactantCount, productCount, 0, false);
            }
        }
        return new HeavyAtomMappingCoverage(reactantCount, productCount, reactantCount - reactants.size(), true);
    }

    /** Returns whether every heavy atom has a valid partner on the opposite side. */
    public boolean isComplete() {
        return valid && mappedAtoms > 0 && reactantAtoms == mappedAtoms && productAtoms == mappedAtoms;
    }

    private static Set<IAtom> heavyAtoms(IAtomContainerSet molecules) {
        Set<IAtom> atoms = newSetFromMap(new IdentityHashMap<>());
        for (IAtomContainer container : molecules.atomContainers()) {
            for (IAtom atom : container.atoms()) {
                if (!Objects.equals(atom.getAtomicNumber(), 1)) {
                    atoms.add(AtomRef.deref(atom));
                }
            }
        }
        return atoms;
    }
}
