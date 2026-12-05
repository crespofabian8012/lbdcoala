package lbdcoala.beast.evolution.populationfunction;

import beast.base.inference.parameter.RealParameter;
import org.junit.Test;

import static org.junit.Assert.*;

public class LimitBirthDeathApproximationTest {

    static LimitBirthDeathApproximation lbd(double delta, double T, double popSize) {
        LimitBirthDeathApproximation f = new LimitBirthDeathApproximation();
        f.initByName("scaledGrowthRate", new RealParameter(Double.toString(delta)),
                     "timeOrigin", new RealParameter(Double.toString(T)),
                     "popSize", new RealParameter(Double.toString(popSize)),
                     "K", 0.8);
        return f;
    }

    /** With popSize = 0.5 the intensity is (2/K) log(...): same values as the
     *  Python library (lbdcoal.coalescent.lbd.Fmodel). */
    @Test
    public void matchesPythonLibrary() {
        double[][] ref = {
            {0.3, 1.0, 5.0, 1.1285578935552165},
            {0.05, 0.2, 40.0, 0.3012387716425753},
            {1.2, 2.0, 0.5, 3.147642001509487},
        };
        for (double[] r : ref)
            assertEquals(r[3], lbd(r[2], r[1], 0.5).getIntensity(r[0]), 1e-12);
    }

    /** Lambda(t) = integral of 1 / N(u): checks getPopSize against getIntensity. */
    @Test
    public void intensityIsIntegralOfInversePopSize() {
        LimitBirthDeathApproximation f = lbd(6.0, 0.9, 0.5);
        double t = 0.6;
        int n = 200000;
        double h = t / n, s = 0;
        for (int i = 0; i < n; i++) s += h / f.getPopSize((i + 0.5) * h);
        assertEquals(f.getIntensity(t), s, 1e-6);
    }

    @Test
    public void inverseAndIntegral() {
        LimitBirthDeathApproximation f = lbd(12.0, 0.4, 0.5);
        for (double t : new double[]{0.01, 0.1, 0.3, 0.39}) {
            assertEquals(t, f.getInverseIntensity(f.getIntensity(t)), 1e-10);
            if (t > 0.05)
                assertEquals(f.getIntensity(t) - f.getIntensity(0.05), f.getIntegral(0.05, t), 1e-10);
        }
        assertEquals(Double.POSITIVE_INFINITY, f.getIntensity(0.4), 0.0);
    }
}
