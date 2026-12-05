package lbdcoala.beast.evolution.errormodel;

import beast.base.core.Citation;
import beast.base.core.Description;
import beast.base.core.Input;
import beast.base.evolution.datatype.DataType;
import beast.base.inference.parameter.RealParameter;
import lbdcoala.beast.evolution.datatype.NucleotideDiploid16;

import static beast.base.evolution.datatype.DataType.GAP_CHAR;
import static beast.base.evolution.datatype.DataType.MISSING_CHAR;

/**
 * GT16 error model for single-cell DNA sequencing data (Kozlov et al. 2022, CellPhy).
 *
 * Models two error sources in single-cell whole-genome amplification (scWGA) sequencing:
 *
 * <h3>delta (d) — Allelic Dropout (ADO)</h3>
 * Genotype-level ADO probability: d = P(at least one allele drops out in a heterozygous site).
 * The CellPhy formula uses d/2 as the probability that a specific allele is lost, which is
 * a linear approximation of the exact simulator relationship.
 *
 * <p><b>tumor_coal simulator convention (mutationModel.cpp:1860):</b><br>
 * The simulator converts genotype-level d to per-allele rate:
 * {@code perAlleleRate = 1 - sqrt(1 - d)}
 * and applies it independently to each allele. For heterozygous (a,b):
 * {@code P(aa|ab)_sim = r*(1-r) = (1-sqrt(1-d))*sqrt(1-d)}
 * <p>
 * <b>CellPhy approximation used here:</b><br>
 * {@code P(aa|ab) ≈ d/2}  (first-order approximation, exact when d→0)
 * <p>
 * <b>Relative error by d:</b> d=0.05→1.3%, d=0.10→2.7%, d=0.20→5.9%, d=0.30→9.8%.
 * Acceptable for typical datasets where d ≈ 0.05–0.20.
 * Use {@link lbdcoala.beast.util.SimulatorParameterConverter#genotypeToAlleleADORate(double)}
 * to see the per-allele rate implied by a given d.
 *
 * <h3>epsilon (e) — Sequencing / Amplification Error</h3>
 * Genotype-level error rate in the CellPhy model. This is NOT the same as the
 * per-allele error rate used by the tumor_coal simulator parameter {@code G} (genotypingError).
 *
 * <p><b>Parameter conversion from a per-allele error rate G:</b><br>
 * {@code epsilon ≈ 2 * G}.
 * Derivation: under this model a true homozygote is observed as a heterozygote with
 * total probability (1-d)*e, and P(aa|aa) = 1 - e + d*e/2. With each allele misread
 * independently with probability G, these are 2G(1-G) ≈ 2G and (1-G)^2 ≈ 1 - 2G.
 * Equivalently, a specific phased observation (a,c) from (a,b) needs allele 2 misread
 * as c: (1-d)*e/6 = G/3, so e = 2G.
 * See {@link lbdcoala.beast.util.SimulatorParameterConverter#simulatorSeqErrorToInferenceEpsilon(double)}.
 *
 * <h3>Exact probability formulas (CellPhy paper, Table 1)</h3>
 *
 * True homozygous (a,a):
 * <pre>
 *   P(aa|aa) = (1-e) + (1/2)*d*e
 *   P(ab|aa) = P(ba|aa) = (1-d)*(1/6)*e     [one correct, one wrong]
 *   P(bb|aa) = (1/6)*d*e                    [dropout + substitution error]
 *   P(bc|aa) = 0                            [impossible from single-allele source]
 * </pre>
 *
 * True heterozygous (a,b):
 * <pre>
 *   P(ab|ab) = (1-d)*(1-e)
 *   P(aa|ab) = P(bb|ab) = (1/2)*d + (1/6)*e - (1/3)*d*e
 *   P(cc|ab) = (1/6)*d*e
 *   P(ac|ab) = P(cb|ab) = (1-d)*(1/6)*e
 *   P(cd|ab) = 0
 * </pre>
 *
 * Recommended priors (Alves et al. 2025): Beta(1,2) on both delta and epsilon.
 */
@Description("GT16 diploid error model for single-cell cancer sequencing (CellPhy formulas)")
@Citation(value = "Kozlov A. et al. (2022). CellPhy: accurate and fast probabilistic inference " +
        "of single-cell phylogenies from scDNA-seq data. Genome Biol 23, 37.",
        year = 2022, firstAuthorSurname = "Kozlov")
public class GT16ErrorModel extends ErrorModel {

    public final Input<RealParameter> deltaInput = new Input<>("delta",
            "allelic dropout (ADO) probability d ∈ [0,1]. Recommended prior: Beta(1,2).",
            Input.Validate.REQUIRED);

    public final Input<RealParameter> epsilonInput = new Input<>("epsilon",
            "sequencing/amplification error probability e ∈ [0,1]. Recommended prior: Beta(1,2).",
            Input.Validate.REQUIRED);

    private RealParameter delta;
    private RealParameter epsilon;

    @Override
    public void initAndValidate() {
        super.initAndValidate();
        delta = deltaInput.get();
        epsilon = epsilonInput.get();
        if (updateMatrix) {
            setupErrorMatrix();
            updateMatrix = false;
        }
    }

    @Override
    public double getProbability(int observedState, int trueState) {
        String observedStr = datatype.getCharacter(observedState);
        String gap = Character.toString(GAP_CHAR);
        String missing = Character.toString(MISSING_CHAR);
        if (observedStr.equals(gap) || observedStr.equals(missing)) {
            return 1.0;
        }
        if (datatype.isAmbiguousCode(observedState)) {
            int[] codes = datatype.getStatesForCode(observedState);
            double prob = 0.0;
            for (int c : codes) {
                prob += getProbabilityUnambiguous(c, trueState);
            }
            return prob;
        }
        return getProbabilityUnambiguous(observedState, trueState);
    }

    private double getProbabilityUnambiguous(int obs, int trueState) {
        double d = delta.getValue();
        double e = epsilon.getValue();
        final int bases = 4;

        int tA = trueState / bases;  // true allele 1 (0=A,1=C,2=G,3=T)
        int tB = trueState % bases;  // true allele 2
        int oA = obs / bases;        // observed allele 1
        int oB = obs % bases;        // observed allele 2

        if (tA == tB) {
            // true state is homozygous (a,a)
            if (obs == trueState) {
                // P(aa|aa) = (1 - e) + (1/2) * d * e
                return (1 - e) + 0.5 * d * e;
            } else if (oA == tA || oB == tB) {
                // P(ab|aa) = P(ba|aa) = (1-d) * (1/6) * e
                return (1 - d) * (1.0 / 6.0) * e;
            } else if (oA == oB) {
                // P(bb|aa) = (1/6) * d * e
                return (1.0 / 6.0) * d * e;
            } else {
                // P(bc|aa) = 0
                return 0.0;
            }
        } else {
            // true state is heterozygous (a,b)
            if (obs == trueState) {
                // P(ab|ab) = (1 - d) * (1 - e)
                return (1 - d) * (1 - e);
            } else if (oA == oB) {
                // observed is homozygous
                if (oA == tA || oA == tB) {
                    // P(aa|ab) = P(bb|ab) = (1/2)*d + (1/6)*e - (1/3)*d*e
                    return 0.5 * d + (1.0 / 6.0) * e - (1.0 / 3.0) * d * e;
                } else {
                    // P(cc|ab) = (1/6)*d*e
                    return (1.0 / 6.0) * d * e;
                }
            } else {
                // observed is heterozygous (c,d) ≠ (a,b)
                if (oA == tA || oB == tB) {
                    // P(ac|ab) = P(cb|ab) = (1-d)*(1/6)*e
                    return (1 - d) * (1.0 / 6.0) * e;
                } else {
                    // P(cd|ab) = 0
                    return 0.0;
                }
            }
        }
    }

    @Override
    public double[] getProbabilities(int observedState) {
        if (updateMatrix) {
            setupErrorMatrix();
            updateMatrix = false;
        }
        return errorMatrix[observedState];
    }

    @Override
    public boolean canHandleDataType(DataType datatype) {
        return datatype instanceof NucleotideDiploid16;
    }
}
