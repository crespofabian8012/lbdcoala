package lbdcoala.beast.evolution.errormodel;

import beast.base.core.Description;
import beast.base.core.Input;
import beast.base.evolution.datatype.DataType;
import beast.base.inference.CalculationNode;

/**
 * Abstract base class for error models in single-cell sequencing.
 * Provides the error matrix: errorMatrix[observedState][trueState] = P(obs|true).
 *
 * Modelled after Phylonco's ErrorModel (Chen et al. 2022).
 */
@Description("Abstract error model for single-cell DNA sequencing data")
public abstract class ErrorModel extends CalculationNode {

    public final Input<DataType> datatypeInput = new Input<>("datatype",
            "the datatype of the alignment", Input.Validate.REQUIRED);

    protected DataType.Base datatype;
    protected double[][] errorMatrix;
    protected boolean updateMatrix = true;

    @Override
    public void initAndValidate() {
        datatype = (DataType.Base) datatypeInput.get();
        if (datatype != null && !canHandleDataType(datatype)) {
            throw new IllegalArgumentException(
                    "Error model cannot handle data type: " + datatype.getTypeDescription());
        }
    }

    /** P(observedState | trueState) — handles gap, missing, and ambiguous codes. */
    public abstract double getProbability(int observedState, int trueState);

    /** Returns P(observedState | trueState) for all trueState values (a column of the error matrix). */
    public abstract double[] getProbabilities(int observedState);

    /** True if this error model can handle the given data type. */
    public abstract boolean canHandleDataType(DataType datatype);

    /** Rebuilds errorMatrix from current parameter values. */
    public void setupErrorMatrix() {
        if (errorMatrix == null) {
            errorMatrix = new double[datatype.mapCodeToStateSet.length][datatype.getStateCount()];
        }
        for (int trueState = 0; trueState < datatype.getStateCount(); trueState++) {
            for (int obsState = 0; obsState < datatype.mapCodeToStateSet.length; obsState++) {
                errorMatrix[obsState][trueState] = getProbability(obsState, trueState);
            }
        }
    }

    public boolean getUpdateFlag() { return updateMatrix; }
    public void setUpdateFlag(boolean status) { updateMatrix = status; }

    @Override
    public void store() {
        super.store();
    }

    /**
     * After a rejected proposal the parameters are restored, but errorMatrix was
     * refilled in place with the proposed values: mark it for rebuilding so the
     * next request recomputes it from the restored parameters.
     */
    @Override
    public void restore() {
        updateMatrix = true;
        super.restore();
    }

    @Override
    public boolean requiresRecalculation() {
        updateMatrix = true;
        return true;
    }
}
