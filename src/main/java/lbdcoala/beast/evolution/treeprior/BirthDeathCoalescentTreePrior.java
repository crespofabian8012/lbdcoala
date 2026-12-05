package lbdcoala.beast.evolution.treeprior;

import java.util.List;
import java.util.Random;

import beast.base.core.Citation;
import beast.base.core.Description;
import beast.base.core.Input;
import beast.base.inference.Distribution;
import beast.base.inference.State;
import beast.base.inference.parameter.RealParameter;

/**
 * Prior distribution on the time of origin T derived from the Birth-Death process.
 *
 * The density of T given scaled growth rate Delta is (Crespo et al. 2021, Eq. 3 / Appendix B):
 *
 *   f(T | Delta) = Delta^2 * e^{-Delta*T} / (1-e^{-Delta*T})^2 * exp(-Delta*e^{-Delta*T}/(1-e^{-Delta*T}))
 *
 * Log-density:
 *   log f(T | Delta) = 2*log(Delta) - Delta*T - 2*log(1-e^{-Delta*T}) - Delta*e^{-Delta*T}/(1-e^{-Delta*T})
 *
 * This distribution should be included in the BEAST2 posterior alongside the coalescent likelihood.
 *
 * @author Fausto Fabian Crespo Fernandez (original); corrected/extended 2026
 */
@Description("Prior on the time of origin T derived from the Birth-Death process "
        + "(Limit Birth-Death Coalescent, M_K approximation)")
@Citation(value = "Crespo, F., Posada D., Wiuf C. (2021).\n" +
        "Coalescent models derived from Birth Death processes.\n" +
        "Theoretical Population Biology.",
        year = 2021, firstAuthorSurname = "Crespo")
public class BirthDeathCoalescentTreePrior extends Distribution {

    final public Input<RealParameter> scaledGrowthRateInput = new Input<>("scaledGrowthRate",
            "Scaled growth rate Delta = N*(lambda-mu)/lambda (N -> infinity). Must be > 0.",
            Input.Validate.REQUIRED);

    final public Input<RealParameter> timeOriginInput = new Input<>("timeOrigin",
            "Time of origin T in model time. Must be > 0.",
            Input.Validate.REQUIRED);

    @Override
    public void initAndValidate() {
        // nothing to precompute; all computation is per-sample
    }

    /**
     * Log P(T | Delta).
     * Returns NEGATIVE_INFINITY if parameters are out of valid range.
     */
    @Override
    public double calculateLogP() {
        double delta = scaledGrowthRateInput.get().getValue();
        double T = timeOriginInput.get().getValue();

        if (delta <= 0.0 || T <= 0.0) {
            logP = Double.NEGATIVE_INFINITY;
            return logP;
        }

        double expNegDeltaT = Math.exp(-delta * T);
        double oneMinusExpNegDeltaT = 1.0 - expNegDeltaT;

        if (oneMinusExpNegDeltaT <= 0.0) {
            logP = Double.NEGATIVE_INFINITY;
            return logP;
        }

        logP = 2.0 * Math.log(delta)
                - delta * T
                - 2.0 * Math.log(oneMinusExpNegDeltaT)
                - delta * expNegDeltaT / oneMinusExpNegDeltaT;

        return logP;
    }

    @Override
    public List<String> getArguments() {
        return List.of(timeOriginInput.get().getID());
    }

    @Override
    public List<String> getConditions() {
        return List.of(scaledGrowthRateInput.get().getID());
    }

    @Override
    public void sample(State state, Random random) {
        // Exact sampler (v2): with s = e^{-Delta T} / (1 - e^{-Delta T}),
        // f(T | Delta) dT = Delta e^{-Delta s} ds, i.e. s ~ Exp(Delta), so
        // T = log(1 + 1/s) / Delta.
        if (sampledFlag) return;
        sampledFlag = true;
        double delta = scaledGrowthRateInput.get().getValue();
        double s = -Math.log(1.0 - random.nextDouble()) / delta;
        double T = Math.log1p(1.0 / s) / delta;
        timeOriginInput.get().setValue(T);
    }
}
