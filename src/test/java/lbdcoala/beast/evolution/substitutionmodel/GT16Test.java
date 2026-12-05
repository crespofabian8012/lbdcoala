package lbdcoala.beast.evolution.substitutionmodel;

import beast.base.evolution.substitutionmodel.Frequencies;
import beast.base.inference.parameter.RealParameter;
import org.junit.Test;

import static org.junit.Assert.*;

/** Tests of the GT16 class itself (not a copy of its formulas). */
public class GT16Test {

    static GT16 build(String rates, double[] freqs) {
        RealParameter nuc = new RealParameter(rates);
        nuc.initByName("keys", "AC AG AT CG CT GT");
        StringBuilder f = new StringBuilder();
        for (double x : freqs) f.append(x).append(' ');
        Frequencies fr = new Frequencies();
        fr.initByName("frequencies", new RealParameter(f.toString().trim()));
        GT16 m = new GT16();
        m.initByName("nucRates", nuc, "frequencies", fr);
        return m;
    }

    static double[] uniform() {
        double[] p = new double[16];
        java.util.Arrays.fill(p, 1.0 / 16);
        return p;
    }

    static double[] P(GT16 m, double t) {
        double[] mat = new double[256];
        m.getTransitionProbabilities(null, t, 0.0, 1.0, mat);
        return mat;
    }

    @Test
    public void rowsSumToOne() {
        GT16 m = build("0.5 2.0 0.7 1.1 2.4 0.9", uniform());
        for (double t : new double[]{0.01, 0.3, 2.0, 20.0}) {
            double[] p = P(m, t);
            for (int i = 0; i < 16; i++) {
                double s = 0;
                for (int j = 0; j < 16; j++) s += p[16 * i + j];
                assertEquals(1.0, s, 1e-10);
            }
        }
    }

    /** Equal rates and frequencies give two independent Jukes-Cantor alleles,
     *  each at rate 1/2, so the genotype leaves its state at rate 1 (= theta). */
    @Test
    public void equalRatesGiveGTJC16() {
        GT16 m = build("1 1 1 1 1 1", uniform());
        double t = 0.7;
        double e = Math.exp(-4.0 * (0.5 * t) / 3.0);
        double same = 0.25 + 0.75 * e, diff = 0.25 - 0.25 * e;
        double[] p = P(m, t);
        for (int i = 0; i < 16; i++)
            for (int j = 0; j < 16; j++) {
                double a = (i / 4 == j / 4) ? same : diff;
                double b = (i % 4 == j % 4) ? same : diff;
                assertEquals(a * b, p[16 * i + j], 1e-10);
            }
    }

    @Test
    public void reversibleWithUnequalFrequencies() {
        double[] pi = new double[16];
        double s = 0;
        for (int i = 0; i < 16; i++) { pi[i] = 1.0 + 0.3 * i; s += pi[i]; }
        for (int i = 0; i < 16; i++) pi[i] /= s;
        GT16 m = build("0.5 2.0 0.7 1.1 2.4 0.9", pi);
        double[] p = P(m, 0.4);
        for (int i = 0; i < 16; i++)
            for (int j = 0; j < 16; j++)
                assertEquals(pi[i] * p[16 * i + j], pi[j] * p[16 * j + i], 1e-12);
    }

    @Test
    public void noDoubleMutationsInShortTime() {
        GT16 m = build("1 1 1 1 1 1", uniform());
        double h = 1e-5;
        double[] p = P(m, h);
        // AA (0) -> CC (5) needs two allele changes: O(h^2)
        assertTrue(p[5] < 1e-8);
        // AA -> AC (1): one allele change, rate 1/6 per neighbour after normalisation
        assertEquals(1.0 / 6.0, p[1] / h, 1e-3);
    }
}
