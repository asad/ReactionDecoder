package org.openscience.smsd;

import org.junit.Test;
import org.openscience.cdk.interfaces.IAtomContainer;
import org.openscience.cdk.silent.SilentChemObjectBuilder;
import org.openscience.cdk.smiles.SmilesParser;
import org.openscience.smsd.BaseMapping.Algorithm;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertNull;

public class ChemicalFiltersEnergyTest {

    @Test
    public void energyScoringPreservesInputAtomProperties() throws Exception {
        SmilesParser parser = new SmilesParser(SilentChemObjectBuilder.getInstance());
        IAtomContainer query = parser.parseSmiles("CC");
        IAtomContainer target = parser.parseSmiles("CCO");
        query.getAtom(0).setProperty("Energy", "query property");
        target.getAtom(2).setProperty("Energy", "target property");
        Isomorphism mapping = new Isomorphism(query, target, Algorithm.VFLibMCS,
                AtomBondMatcher.atomMatcher(false, false), AtomBondMatcher.bondMatcher(false, false));

        mapping.setChemFilters(false, false, true);

        assertEquals(2, mapping.getFirstAtomMapping().getCount());
        assertEquals(358.0, mapping.getEnergyScore(0), 0.0);
        assertEquals("query property", query.getAtom(0).getProperty("Energy"));
        assertEquals("target property", target.getAtom(2).getProperty("Energy"));
        assertNull(query.getAtom(1).getProperty("Energy"));
    }
}
