package lbdcoala.beast.evolution.populationfunction;

import java.util.ArrayList;
import java.util.List;

import beast.base.core.Citation;
import beast.base.core.Description;
import beast.base.core.Input;
import beast.base.evolution.tree.coalescent.PopulationFunction;
import beast.base.inference.parameter.RealParameter;

/**
 * M_K approximation to the Limit Birth-Death coalescent.
 *
 * Population size: N(t) = theta * h(t, T, Delta)
 *
 * h(t,T,Delta) = e^{-Delta*t} * (1-e^{-Delta*(T-t)})^2 / (1-e^{-Delta*T})^2
 *              + (K/Delta) * (1-e^{-Delta*(T-t)}) * (1-e^{-Delta*t}) / (1-e^{-Delta*T})
 *
 * Cumulative intensity (BEAST2 getIntensity):
 * Lambda(t) = (1/(theta*K)) * log( (a*e^{Delta*t} + b) / (1 - e^{-Delta*(T-t)}) )
 * where a = (K/Delta)*(1-e^{-Delta*T}) - e^{-Delta*T}
 *       b = 1 - (K/Delta)*(1-e^{-Delta*T})
 *
 * @author Fausto Fabian Crespo Fernandez (original), corrected 2026
 */
@Description("Coalescent approximation to Limit Birth Death coalescent process (M_K model)")
@Citation(value = "Crespo, F., Posada D., Wiuf C. (2021).\n" +
        "Coalescent models derived from Birth Death processes.\n" +
        "Theoretical Population Biology.",
        year = 2021, firstAuthorSurname = "Crespo")
public class LimitBirthDeathApproximation extends PopulationFunction.Abstract {

    final public Input<RealParameter> scaledGrowthRateParameterInput = new Input<>("scaledGrowthRate",
            "Scaled growth rate Delta = N*(lambda-mu)/lambda (N -> infinity). Must be > 0.",
            Input.Validate.REQUIRED);

    final public Input<RealParameter> timeOriginParameterInput = new Input<>("timeOrigin",
            "Time of origin T in model time (units of N/lambda). Must be > 0.",
            Input.Validate.REQUIRED);

    final public Input<Double> KParameterInput = new Input<>("K",
            "Approximation order K in M_K model. Default 0.8.", 0.8);

    final public Input<RealParameter> scaledMutRateParameterInput = new Input<>("popSize",
            "Effective population size theta at present time (t=0). Acts as N_0 scale.",
            Input.Validate.REQUIRED);

    private double K;

    @Override
    public void initAndValidate() {
        K = KParameterInput.get();
        if (K <= 0) {
            throw new IllegalArgumentException("K must be positive, got: " + K);
        }
        timeOriginParameterInput.get().setBounds(1e-10, Double.MAX_VALUE);
        scaledGrowthRateParameterInput.get().setBounds(1e-10, Double.MAX_VALUE);
        scaledMutRateParameterInput.get().setBounds(1e-10, Double.MAX_VALUE);
    }

    /** Present-day effective population size theta = N(0). */
    public double getTheta() {
        return scaledMutRateParameterInput.get().getValue();
    }

    /** Scaled growth rate Delta. */
    public double getDelta() {
        return scaledGrowthRateParameterInput.get().getValue();
    }

    /** Time of origin T in model time. */
    public double getT() {
        return timeOriginParameterInput.get().getValue();
    }

    /**
     * Relative population size h(t, T, Delta).
     * h(0) = 1, h(T) = 0 (population born from single ancestor at T).
     * Returns 0 for t >= T.
     */
    private double computeH(double t) {
        double delta = getDelta();
        double T = getT();
        if (t >= T) return 0.0;
        double expNegDeltaT = Math.exp(-delta * T);
        double expNegDeltaT_t = Math.exp(-delta * (T - t));
        double expNegDeltaT_val = Math.exp(-delta * t);
        double oneMinusExpNegDeltaT = 1.0 - expNegDeltaT;
        double oneMinusExpNegDeltaT_t = 1.0 - expNegDeltaT_t;
        double oneMinusExpNegDeltat = 1.0 - expNegDeltaT_val;

        double term1 = expNegDeltaT_val * (oneMinusExpNegDeltaT_t * oneMinusExpNegDeltaT_t)
                / (oneMinusExpNegDeltaT * oneMinusExpNegDeltaT);
        double term2 = (K / delta) * oneMinusExpNegDeltaT_t * oneMinusExpNegDeltat / oneMinusExpNegDeltaT;
        return term1 + term2;
    }

    /**
     * Effective population size N(t) = theta * h(t, T, Delta).
     * Returns a near-zero value for t >= T (origin boundary).
     */
    @Override
    public double getPopSize(double t) {
        double theta = getTheta();
        if (t <= 0.0) return theta;
        double h = computeH(t);
        if (h <= 0.0) return 1e-100;
        return theta * h;
    }

    /**
     * Cumulative coalescent intensity Lambda(t) = integral_0^t 1/N(u) du.
     *
     * Analytical formula:
     *   Lambda(t) = (1/(theta*K)) * log( (a*e^{Delta*t} + b) / (1 - e^{-Delta*(T-t)}) )
     * where:
     *   a = (K/Delta)*(1 - e^{-Delta*T}) - e^{-Delta*T}
     *   b = 1 - (K/Delta)*(1 - e^{-Delta*T})
     *
     * Returns POSITIVE_INFINITY for t >= T.
     */
    @Override
    public double getIntensity(double t) {
        if (t <= 0.0) return 0.0;
        double delta = getDelta();
        double T = getT();
        double theta = getTheta();
        if (t >= T) return Double.POSITIVE_INFINITY;

        double expNegDeltaT = Math.exp(-delta * T);
        double oneMinusExpNegDeltaT = 1.0 - expNegDeltaT;
        double a = (K / delta) * oneMinusExpNegDeltaT - expNegDeltaT;
        double b = 1.0 - (K / delta) * oneMinusExpNegDeltaT;

        double expDeltaT = Math.exp(delta * t);
        double denominator = 1.0 - expNegDeltaT * expDeltaT; // = 1 - e^{-Delta*(T-t)}
        if (denominator <= 0.0) return Double.POSITIVE_INFINITY;

        double numerator = a * expDeltaT + b;
        if (numerator <= 0.0) return Double.POSITIVE_INFINITY;

        return (1.0 / (theta * K)) * Math.log(numerator / denominator);
    }

    /**
     * Integral of 1/N(t) from start to finish = Lambda(finish) - Lambda(start).
     *
     * Direct analytical computation avoids cancellation:
     *   = (1/(theta*K)) * log( [(a*e^{Delta*finish}+b) * (1-e^{-Delta*(T-start)})]
     *                        / [(a*e^{Delta*start}+b)  * (1-e^{-Delta*(T-finish)})] )
     */
    @Override
    public double getIntegral(double start, double finish) {
        if (finish <= start) return 0.0;
        double delta = getDelta();
        double T = getT();
        double theta = getTheta();

        if (start >= T) return Double.POSITIVE_INFINITY;
        if (finish >= T) return Double.POSITIVE_INFINITY;

        double expNegDeltaT = Math.exp(-delta * T);
        double oneMinusExpNegDeltaT = 1.0 - expNegDeltaT;
        double a = (K / delta) * oneMinusExpNegDeltaT - expNegDeltaT;
        double b = 1.0 - (K / delta) * oneMinusExpNegDeltaT;

        double expDeltaFinish = Math.exp(delta * finish);
        double expDeltaStart = Math.exp(delta * start);

        double denomStart = 1.0 - expNegDeltaT * expDeltaStart;  // 1 - e^{-Delta*(T-start)}
        double denomFinish = 1.0 - expNegDeltaT * expDeltaFinish; // 1 - e^{-Delta*(T-finish)}

        if (denomStart <= 0.0 || denomFinish <= 0.0) return Double.POSITIVE_INFINITY;

        double numFinish = a * expDeltaFinish + b;
        double numStart = a * expDeltaStart + b;

        if (numFinish <= 0.0 || numStart <= 0.0) return Double.POSITIVE_INFINITY;

        return (1.0 / (theta * K)) * Math.log((numFinish * denomStart) / (numStart * denomFinish));
    }

    /**
     * Inverse of Lambda: find t such that Lambda(t) = x.
     *
     * Solving: (a*e^{Delta*t} + b) / (1 - e^{-Delta*T}*e^{Delta*t}) = E = e^{theta*K*x}
     *   => e^{Delta*t} = (E - b) / (a + E * e^{-Delta*T})
     *   => t = (1/Delta) * log((E - b) / (a + E * e^{-Delta*T}))
     */
    @Override
    public double getInverseIntensity(double x) {
        if (x <= 0.0) return 0.0;
        double delta = getDelta();
        double T = getT();
        double theta = getTheta();

        double expNegDeltaT = Math.exp(-delta * T);
        double oneMinusExpNegDeltaT = 1.0 - expNegDeltaT;
        double a = (K / delta) * oneMinusExpNegDeltaT - expNegDeltaT;
        double b = 1.0 - (K / delta) * oneMinusExpNegDeltaT;

        double E = Math.exp(theta * K * x);
        double numerator = E - b;
        double denominator = a + E * expNegDeltaT;

        if (denominator <= 0.0 || numerator <= 0.0) return T;

        double expDeltaT = numerator / denominator;
        if (expDeltaT <= 0.0) return 0.0;

        double t = Math.log(expDeltaT) / delta;
        return Math.min(t, T);
    }

    /**
     * Log-density of time of origin T given Delta (Birth-Death prior):
     *   log f(T|Delta) = 2*log(Delta) - Delta*T - 2*log(1-e^{-Delta*T}) - Delta*e^{-Delta*T}/(1-e^{-Delta*T})
     *
     * Used by BirthDeathCoalescentTreePrior.
     */
    public double logTimeOriginDensity() {
        double delta = getDelta();
        double T = getT();
        double expNegDeltaT = Math.exp(-delta * T);
        double oneMinusExpNegDeltaT = 1.0 - expNegDeltaT;
        if (oneMinusExpNegDeltaT <= 0.0) return Double.NEGATIVE_INFINITY;
        return 2.0 * Math.log(delta)
                - delta * T
                - 2.0 * Math.log(oneMinusExpNegDeltaT)
                - delta * expNegDeltaT / oneMinusExpNegDeltaT;
    }

    @Override
    public List<String> getParameterIds() {
        List<String> paramIDs = new ArrayList<>();
        paramIDs.add(scaledGrowthRateParameterInput.get().getID());
        paramIDs.add(timeOriginParameterInput.get().getID());
        paramIDs.add(scaledMutRateParameterInput.get().getID());
        return paramIDs;
    }
}
