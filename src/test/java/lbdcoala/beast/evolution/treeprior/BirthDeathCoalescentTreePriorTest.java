package lbdcoala.beast.evolution.treeprior;

import beast.base.inference.State;
import beast.base.inference.parameter.RealParameter;
import org.junit.Test;

import java.util.Arrays;
import java.util.Random;

import static org.junit.Assert.*;

public class BirthDeathCoalescentTreePriorTest {

    RealParameter delta = new RealParameter("8.0");
    RealParameter T = new RealParameter("0.3");

    BirthDeathCoalescentTreePrior prior() {
        BirthDeathCoalescentTreePrior p = new BirthDeathCoalescentTreePrior();
        p.initByName("scaledGrowthRate", delta, "timeOrigin", T);
        return p;
    }

    /** f(T | Delta) integrates to one (substitution u = F(T)). */
    @Test
    public void densityIsNormalised() {
        BirthDeathCoalescentTreePrior p = prior();
        double sum = 0, a = 1e-4, b = 6.0;
        int n = 400000;
        double h = (b - a) / n;
        for (int i = 0; i < n; i++) {
            T.setValue(a + (i + 0.5) * h);
            sum += Math.exp(p.calculateLogP()) * h;
        }
        assertEquals(1.0, sum, 1e-4);
    }

    /** The sampler matches P(T <= t) = exp(-Delta / (e^{Delta t} - 1)). */
    @Test
    public void samplerMatchesCdf() {
        BirthDeathCoalescentTreePrior p = prior();
        Random rng = new Random(1);
        int n = 20000;
        double[] u = new double[n];
        double dl = delta.getValue();
        for (int i = 0; i < n; i++) {
            p.sample(new State(), rng);
            double t = T.getValue();
            u[i] = Math.exp(-dl / Math.expm1(dl * t));
            p.sampledFlag = false;
        }
        Arrays.sort(u);
        double ks = 0;
        for (int i = 0; i < n; i++) ks = Math.max(ks, Math.abs(u[i] - (i + 0.5) / n));
        assertTrue("KS distance " + ks, ks < 0.015);
    }
}
