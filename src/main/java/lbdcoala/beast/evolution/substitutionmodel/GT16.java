package lbdcoala.beast.evolution.substitutionmodel;

import beast.base.core.Citation;
import beast.base.core.Description;
import beast.base.core.Input;
import beast.base.evolution.datatype.DataType;
import beast.base.evolution.substitutionmodel.GeneralSubstitutionModel;
import beast.base.evolution.substitutionmodel.SubstitutionModel;
import beast.base.inference.parameter.RealParameter;
import lbdcoala.beast.evolution.datatype.NucleotideDiploid16;

import java.util.Arrays;
import java.util.List;

/**
 * GT16 substitution model for phased diploid genotypes (Kozlov et al. 2022, CellPhy).
 *
 * 16 states = all ordered nucleotide pairs (a,b), a,b ∈ {A=0,C=1,G=2,T=3}.
 * State index: i = a*4 + b.
 *
 * Rate matrix Q:
 *   Q[i][j] = nucRate(a→c) * π[j]   if b==d (only allele 1 mutates, a→c)
 *   Q[i][j] = nucRate(b→d) * π[j]   if a==c (only allele 2 mutates, b→d)
 *   Q[i][j] = 0                     if both alleles differ (simultaneous double mutation)
 *
 * 6 symmetric GTR nuclear rates: rAC, rAG, rAT, rCG, rCT, rGT.
 * Recommended prior (Alves et al. 2025): Dirichlet(1,2,1,1,2,1) —
 *   rAG and rCT get weight 2 as purine/pyrimidine transitions.
 *
 * 16 genotype frequencies with recommended prior Dirichlet(3,...,3).
 */
@Description("GT16 diploid substitution model for single-cell cancer sequencing (CellPhy)")
@Citation(value = "Kozlov A. et al. (2022). CellPhy: accurate and fast probabilistic inference " +
        "of single-cell phylogenies from scDNA-seq data. Genome Biol 23, 37.",
        year = 2022, firstAuthorSurname = "Kozlov")
public class GT16 extends GeneralSubstitutionModel implements SubstitutionModel {

    public final Input<RealParameter> nucRatesInput = new Input<>("nucRates",
            "Six nuclear rates: AC, AG, AT, CG, CT, GT. " +
            "Recommended prior: Dirichlet(1,2,1,1,2,1). Keys must be set.",
            Input.Validate.REQUIRED);

    private RealParameter rates;

    public GT16() {
        super.ratesInput.setRule(Input.Validate.OPTIONAL);
    }

    @Override
    public void initAndValidate() {
        rates = nucRatesInput.get();

        if (super.ratesInput.get() != null) {
            throw new IllegalArgumentException("Use 'nucRates' not 'rates' for GT16.");
        }
        if (rates == null || rates.getDimension() != 6) {
            throw new IllegalArgumentException("nucRates must have exactly 6 values (AC,AG,AT,CG,CT,GT).");
        }
        List<String> keys = Arrays.asList("AC", "AG", "AT", "CG", "CT", "GT");
        for (String k : keys) {
            if (rates.getValue(k) == null) {
                throw new IllegalArgumentException("nucRates missing key: " + k);
            }
        }

        frequencies = frequenciesInput.get();
        updateMatrix = true;
        nrOfStates = 16;
        rateMatrix = new double[nrOfStates][nrOfStates];
        try {
            eigenSystem = createEigenSystem();
        } catch (Exception e) {
            e.printStackTrace();
        }
    }

    @Override
    public void setupRelativeRates() {
        // not used — we override setupRateMatrixUnnormalized directly
    }

    @Override
    public void setupRateMatrix() {
        setupRateMatrixUnnormalized();
        normalize();
    }

    @Override
    protected void setupRateMatrixUnnormalized() {
        double[] pi = frequencies.getFreqs();
        double rAC = rates.getValue("AC");
        double rAG = rates.getValue("AG");
        double rAT = rates.getValue("AT");
        double rCG = rates.getValue("CG");
        double rCT = rates.getValue("CT");
        double rGT = rates.getValue("GT");

        rateMatrix = new double[nrOfStates][nrOfStates];
        final int bases = 4;

        for (int i = 0; i < nrOfStates; i++) {
            for (int j = 0; j < nrOfStates; j++) {
                if (i == j) { rateMatrix[i][j] = 0.0; continue; }

                int fromA = i / bases, fromB = i % bases;
                int toA   = j / bases, toB   = j % bases;

                // Double mutation: both alleles differ → rate = 0
                if (fromA != toA && fromB != toB) { rateMatrix[i][j] = 0.0; continue; }

                // Identify which nucleotide pair is changing
                int first, second;
                if (fromA == toA) {
                    // allele 2 changes: fromB → toB
                    first  = Math.min(fromB, toB);
                    second = Math.max(fromB, toB);
                } else {
                    // allele 1 changes: fromA → toA
                    first  = Math.min(fromA, toA);
                    second = Math.max(fromA, toA);
                }

                double nucRate;
                int pair = first * 10 + second;
                switch (pair) {
                    case 1:  nucRate = rAC; break; // A↔C
                    case 2:  nucRate = rAG; break; // A↔G (transition)
                    case 3:  nucRate = rAT; break; // A↔T
                    case 12: nucRate = rCG; break; // C↔G
                    case 13: nucRate = rCT; break; // C↔T (transition)
                    case 23: nucRate = rGT; break; // G↔T
                    default: nucRate = 0.0;
                }

                // Q[i][j] = nucRate * π[j]  (ensures detailed balance: π[i]*Q[i][j] = π[j]*Q[j][i])
                rateMatrix[i][j] = nucRate * pi[j];
            }
        }

        // Set diagonal: Q[i][i] = -Σ_{j≠i} Q[i][j]
        for (int i = 0; i < nrOfStates; i++) {
            double rowSum = 0.0;
            for (int j = 0; j < nrOfStates; j++) {
                if (i != j) rowSum += rateMatrix[i][j];
            }
            rateMatrix[i][i] = -rowSum;
        }
    }

    private void normalize() {
        double[] pi = getFrequencies();
        double scale = 0.0;
        for (int i = 0; i < nrOfStates; i++) {
            scale += pi[i] * (-rateMatrix[i][i]);
        }
        scale = 1.0 / scale;
        for (int i = 0; i < nrOfStates; i++) {
            for (int j = 0; j < nrOfStates; j++) {
                rateMatrix[i][j] *= scale;
            }
        }
    }

    @Override
    public int getStateCount() {
        return nrOfStates;
    }

    @Override
    public boolean canHandleDataType(DataType dataType) {
        return dataType instanceof NucleotideDiploid16;
    }
}
