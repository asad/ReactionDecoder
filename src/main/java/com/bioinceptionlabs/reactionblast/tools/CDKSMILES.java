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
package com.bioinceptionlabs.reactionblast.tools;

import java.io.IOException;
import static java.util.logging.Level.SEVERE;

import static org.openscience.cdk.CDKConstants.ATOM_ATOM_MAPPING;
import org.openscience.cdk.exception.CDKException;
import org.openscience.cdk.interfaces.IAtom;
import org.openscience.cdk.interfaces.IAtomContainer;
import static org.openscience.cdk.smiles.CanonSmiAdapter.create;
import org.openscience.cdk.tools.ILoggingTool;
import static org.openscience.cdk.tools.LoggingToolFactory.createLoggingTool;
import org.openscience.smsd.ExtAtomContainerManipulator;
import static org.openscience.smsd.ExtAtomContainerManipulator.cloneWithIDs;
import static org.openscience.smsd.ExtAtomContainerManipulator.removeHydrogensExceptSingleAndPreserveAtomID;

/**
 *
 * @author Syed Asad Rahman <asad.rahman@bioinceptionlabs.com>
 */
public class CDKSMILES {

    private final ILoggingTool LOGGER
            = createLoggingTool(CDKSMILES.class);
    private final IAtomContainer molecule;

    /**
     *
     * @param mol
     * @param removeH
     * @param remove_AAM
     * @throws CloneNotSupportedException
     */
    public CDKSMILES(IAtomContainer mol, boolean removeH, boolean remove_AAM) throws CloneNotSupportedException {
        this.molecule = removeHydrogensExceptSingleAndPreserveAtomID(cloneWithIDs(mol));
        if (remove_AAM) {
            for (IAtom a : molecule.atoms()) {
                a.removeProperty(ATOM_ATOM_MAPPING);
            }
        }
    }

    /**
     *
     * @return
     */
    public String getCanonicalSMILES() {
        String smiles = "NA";
        if (molecule.getAtomCount() == 0) {
            return smiles;
        }
        try {
            ExtAtomContainerManipulator.aromatizeDayLight(molecule);
            return create(molecule);
        } catch (CDKException ex) {
            LOGGER.error("ERROR : in generating CDK SMILES" + molecule.getID());
        } catch (IOException ex) {
            LOGGER.error(SEVERE, null, ex);
        }
        return smiles;
    }
}
