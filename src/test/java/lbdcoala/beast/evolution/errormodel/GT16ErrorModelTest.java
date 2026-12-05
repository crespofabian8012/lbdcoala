package lbdcoala.beast.evolution.errormodel;

import beast.base.inference.parameter.RealParameter;
import lbdcoala.beast.evolution.datatype.NucleotideDiploid16;
import org.junit.Test;

import static org.junit.Assert.*;

/** Tests of GT16ErrorModel itself, against the CellPhy formulas. */
public class GT16ErrorModelTest {

    static final int AA = 0, AC = 1, CA = 4, CC = 5, GG = 10, AT = 3, TC = 13;

    RealParameter d = new RealParameter("0.1");
    RealParameter e = new RealParameter("0.05");
    NucleotideDiploid16 dt = new NucleotideDiploid16();

    GT16ErrorModel model() {
        GT16ErrorModel m = new GT16ErrorModel();
        m.initByName("delta", d, "epsilon", e, "datatype", dt);
        return m;
    }

    @Test
    public void columnsSumToOneOverUnambiguousStates() {
        GT16ErrorModel m = model();
        for (int t = 0; t < 16; t++) {
            double s = 0;
            for (int o = 0; o < 16; o++) s += m.getProbability(o, t);
            assertEquals("true state " + t, 1.0, s, 1e-12);
        }
    }

    @Test
    public void cellphyFormulas() {
        GT16ErrorModel m = model();
        double dd = 0.1, ee = 0.05;
        assertEquals((1 - ee) + 0.5 * dd * ee, m.getProbability(AA, AA), 1e-12);
        assertEquals((1 - dd) * ee / 6, m.getProbability(AC, AA), 1e-12);
        assertEquals(dd * ee / 6, m.getProbability(CC, AA), 1e-12);
        assertEquals((1 - dd) * (1 - ee), m.getProbability(AC, AC), 1e-12);
        assertEquals(0.5 * dd + ee / 6 - dd * ee / 3, m.getProbability(AA, AC), 1e-12);
        assertEquals(dd * ee / 6, m.getProbability(GG, AC), 1e-12);
        assertEquals((1 - dd) * ee / 6, m.getProbability(AT, AC), 1e-12);
        assertEquals(0.0, m.getProbability(TC, AA), 0.0);
    }

    @Test
    public void unphasedCodeSumsBothPhases() {
        GT16ErrorModel m = model();
        int codeM = 16;                         // 'M' = AC or CA
        for (int t = 0; t < 16; t++)
            assertEquals(m.getProbability(AC, t) + m.getProbability(CA, t),
                         m.getProbability(codeM, t), 1e-12);
    }

    @Test
    public void missingDataIsUninformative() {
        GT16ErrorModel m = model();
        int missing = dt.getCodeMap().indexOf('?');
        for (int t = 0; t < 16; t++) assertEquals(1.0, m.getProbability(missing, t), 0.0);
    }

    /** After a rejected change of delta, the error matrix must match the restored value. */
    @Test
    public void restoreRebuildsMatrix() {
        GT16ErrorModel m = model();
        double before = m.getProbabilities(AA)[AC];
        m.store();
        d.setValue(0.4);
        m.requiresRecalculation();
        double proposed = m.getProbabilities(AA)[AC];
        assertNotEquals(before, proposed, 1e-6);
        d.setValue(0.1);          // the parameter goes back to its stored value
        m.restore();
        assertEquals(before, m.getProbabilities(AA)[AC], 1e-15);
    }
}
