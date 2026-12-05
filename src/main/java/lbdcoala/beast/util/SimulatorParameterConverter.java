package lbdcoala.beast.util;

/**
 * Utility class for converting parameters between the tumor_coal C++ simulator
 * and the lbdcoala BEAST2 inference package.

 * The tumor_coal simulator and lbdcoala use nominally the same error model but
 * with different parameterizations. This class documents and implements the
 * exact conversions needed to generate simulator data that is consistent with
 * lbdcoala inference.
 

 * @see lbdcoala.beast.evolution.errormodel.GT16ErrorModel
 */
public class SimulatorParameterConverter {

    private SimulatorParameterConverter() {}

    /**
     * Converts the tumor_coal genotype-level ADO rate to the lbdcoala {@code delta} parameter.
     *
     * <p>The tumor_coal simulator parameter {@code D} (fixedADOrate) is the genotype-level
     * allelic dropout probability — the probability that at least one allele drops out.
     * The lbdcoala GT16ErrorModel {@code delta} uses the same genotype-level convention,
     * so no numerical conversion is needed. The mapping is direct:
     * <pre>
     *     lbdcoala.delta = tumor_coal.D
     * </pre>
     *
     * <p><b>Caveat:</b> The CellPhy formula used in inference approximates
     * {@code P(aa|ab) ≈ d/2}, while the simulator computes the exact value
     * {@code P(aa|ab) = (1-sqrt(1-d))*sqrt(1-d)}. The relative error is:
     * <ul>
     *   <li>d = 0.05 → 1.3% relative error</li>
     *   <li>d = 0.10 → 2.7% relative error</li>
     *   <li>d = 0.20 → 5.9% relative error</li>
     *   <li>d = 0.30 → 9.8% relative error</li>
     * </ul>
     * For d ≤ 0.20, this approximation is acceptable for practical inference.
     *
     * @param simADOrate genotype-level ADO rate from tumor_coal (D parameter, range [0,1])
     * @return lbdcoala {@code delta} value (= simADOrate; returned for clarity)
     */
    public static double simulatorADOtoInferenceADO(double simADOrate) {
        return simADOrate;
    }

    /**
     * Returns the per-allele ADO rate implied by the tumor_coal simulator for a given
     * genotype-level ADO rate.
     *
     * <p>The simulator converts genotype-level {@code d} to per-allele rate {@code r}:
     * <pre>
     *     r = 1 - sqrt(1 - d)
     * </pre>
     * and applies it independently to each allele. This is the exact relationship
     * where {@code d = 1 - (1-r)^2} (independent Bernoulli for each allele).
     *
     * <p>This method is provided for reference to understand the simulator's
     * internal representation, not for direct use in lbdcoala XML.
     *
     * @param genotypeADORate genotype-level ADO rate d ∈ [0,1]
     * @return per-allele ADO rate r = 1 - sqrt(1 - d)
     */
    public static double genotypeToAlleleADORate(double genotypeADORate) {
        return 1.0 - Math.sqrt(1.0 - genotypeADORate);
    }

    /**
     * Converts the tumor_coal per-allele sequencing error rate to the lbdcoala
     * {@code epsilon} parameter.
     *
     * <p>The tumor_coal simulator uses {@code G} (genotypingError) as the per-allele
     * error probability in a 4-state nucleotide substitution matrix Eij, where each
     * incorrect nucleotide is observed with probability G/3.
     *
     * <p>The lbdcoala GT16ErrorModel {@code epsilon} is a genotype-level error rate
     * in the CellPhy formulas. The phased observation (a,c) from the true genotype
     * (a,b) requires allele 2 to be misread as c:
     * <pre>
     *     P(ac|ab) = (1-d) * (1/6) * epsilon      [CellPhy formula]
     *     P(ac|ab) = (1-G) * G/3 ≈ G/3            [per-allele model]
     * </pre>
     * so {@code epsilon = 2 * G}. The same factor follows from the homozygous case:
     * {@code P(aa|aa) = 1 - epsilon + d*epsilon/2} against {@code (1-G)^2 ≈ 1 - 2G}.
     *
     * <p><b>Example:</b> G = 0.01 → epsilon = 0.02.
     *
     * <p><b>Validity:</b> The approximation holds well for G &lt; 0.05. For larger
     * error rates, compute the exact two-allele binomial probability.
     *
     * @param simSeqErrorRate per-allele sequencing error probability G from tumor_coal
     * @return lbdcoala {@code epsilon} value (≈ 2 × G)
     */
    public static double simulatorSeqErrorToInferenceEpsilon(double simSeqErrorRate) {
        return 2.0 * simSeqErrorRate;
    }

    /**
     * Builds a 16-element GT16 frequency array from 4 base nucleotide frequencies,
     * using the product formula {@code pi[ab] = pi[a] * pi[b]}.
     *
     * <p>The tumor_coal simulator evolves maternal and paternal genomes independently
     * with the same 4-nucleotide CTMC model. The stationary distribution of the resulting
     * 16-state GT16 process is the product of the base frequencies:
     * <pre>
     *     pi_GT16(a,b) = pi_4(a) * pi_4(b)
     * </pre>
     * State encoding: state index = a*4 + b, where A=0, C=1, G=2, T=3.
     * States: AA(0), AC(1), AG(2), AT(3), CA(4), CC(5), CG(6), CT(7),
     *         GA(8), GC(9), GG(10), GT(11), TA(12), TC(13), TG(14), TT(15).
     *
     * <p>For equal base frequencies (0.25 each), all 16 GT16 frequencies equal 0.0625.
     *
     * @param baseFreqs 4-element array of nucleotide frequencies [πA, πC, πG, πT],
     *                  must sum to 1.0
     * @return 16-element array of GT16 genotype frequencies in state-index order
     * @throws IllegalArgumentException if baseFreqs does not have length 4 or does not sum to ~1
     */
    public static double[] buildCompatibleGT16Frequencies(double[] baseFreqs) {
        if (baseFreqs == null || baseFreqs.length != 4) {
            throw new IllegalArgumentException("baseFreqs must have exactly 4 elements");
        }
        double sum = 0;
        for (double f : baseFreqs) sum += f;
        if (Math.abs(sum - 1.0) > 1e-6) {
            throw new IllegalArgumentException("baseFreqs must sum to 1.0, got " + sum);
        }
        double[] gt16Freqs = new double[16];
        for (int a = 0; a < 4; a++) {
            for (int b = 0; b < 4; b++) {
                gt16Freqs[a * 4 + b] = baseFreqs[a] * baseFreqs[b];
            }
        }
        return gt16Freqs;
    }

    /**
     * Formats a 16-element GT16 frequency array as a BEAST2 XML parameter value string.
     *
     * @param gt16Freqs 16-element frequency array from {@link #buildCompatibleGT16Frequencies}
     * @return space-separated string of 16 frequency values for use in BEAST2 XML
     */
    public static String toXmlParameterValue(double[] gt16Freqs) {
        if (gt16Freqs.length != 16) throw new IllegalArgumentException("Expected 16 frequencies");
        StringBuilder sb = new StringBuilder();
        for (int i = 0; i < 16; i++) {
            if (i > 0) sb.append(' ');
            sb.append(String.format("%.6f", gt16Freqs[i]));
        }
        return sb.toString();
    }
}
