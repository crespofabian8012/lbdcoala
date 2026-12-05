package lbdcoala.beast.evolution.likelihood;

import beast.base.core.Description;
import beast.base.core.Input;
import beast.base.evolution.alignment.Alignment;
import beast.base.evolution.likelihood.BeerLikelihoodCore;
import beast.base.evolution.likelihood.TreeLikelihood;
import beast.base.evolution.tree.Node;
import beast.base.evolution.tree.Tree;
import lbdcoala.beast.evolution.errormodel.ErrorModel;

import java.util.List;

/**
 * Tree likelihood computation with a genotype error model at the tips.
 *
 * The error model replaces standard tip partial likelihoods with
 * P(observed genotype | true genotype) from the error model matrix.
 * When the error-model parameters change, the tip partials are recomputed
 * (in the likelihood core's update buffer, so a rejected proposal restores
 * the previous ones); tree moves reuse the stored tip partials.
 *
 * Modelled after Phylonco's TreeLikelihoodWithError (Chen et al. 2022).
 */
@Description("Tree likelihood with GT16 error model for single-cell cancer phylogenetics")
public class TreeLikelihoodWithError extends TreeLikelihood {

    public final Input<ErrorModel> errorModelInput = new Input<>("errorModel",
            "Error model for tip likelihood correction (allelic dropout + sequencing error)");

    public final Input<Boolean> useTipsEmpiricalInput = new Input<>("useTipsEmpirical",
            "Use tip ambiguities directly from data instead of error model", false);

    protected ErrorModel errorModel;
    protected boolean useTipsEmpirical;
    protected boolean useTipLikelihoods = true;
    protected boolean useAmbiguities = true;
    private boolean updateLeafPartials = false;

    @Override
    public void initAndValidate() {
        errorModel = errorModelInput.get();
        useTipsEmpirical = useTipsEmpiricalInput.get();
        super.m_useAmbiguities.setValue(useAmbiguities, this);
        super.m_useTipLikelihoods.setValue(useTipLikelihoods, this);
        // force Java implementation (Beagle support via BeagleTreeLikelihoodWithError)
        super.implementationInput.setValue("beast.base.evolution.likelihood.TreeLikelihood", this);
        System.setProperty("java.only", "true");
        super.initAndValidate();
    }

    protected int getTaxonIndex(String taxon, Alignment data) {
        int idx = data.getTaxonIndex(taxon);
        if (idx == -1) {
            if (taxon.startsWith("'") || taxon.startsWith("\"")) {
                idx = data.getTaxonIndex(taxon.substring(1, taxon.length() - 1));
            }
            if (idx == -1) {
                throw new RuntimeException("Cannot find taxon '" + taxon + "' in alignment.");
            }
        }
        return idx;
    }

    /**
     * Returns tip partial likelihoods for a leaf node, applying the error model
     * to convert observed genotype codes into P(trueState) vectors.
     */
    protected double[] getLeafPartials(Node node) {
        Alignment data = dataInput.get();
        int nrOfStates = data.getDataType().getStateCount();
        int nrOfPatterns = data.getPatternCount();
        double[] partials = new double[nrOfPatterns * nrOfStates];
        int taxon = getTaxonIndex(node.getID(), data);
        int i = 0;
        for (int p = 0; p < nrOfPatterns; p++) {
            int observedState = data.getPattern(taxon, p);
            double[] tipLikelihoods;
            if (useTipsEmpirical) {
                tipLikelihoods = data.getTipLikelihoods(taxon, p);
            } else {
                tipLikelihoods = errorModel.getProbabilities(observedState);
            }
            for (int s = 0; s < nrOfStates; s++) {
                partials[i++] = tipLikelihoods[s];
            }
        }
        return partials;
    }

    @Override
    protected boolean requiresRecalculation() {
        hasDirt = Tree.IS_CLEAN;
        if (errorModel != null && errorModel.isDirtyCalculation()) {
            updateLeafPartials = true;
            hasDirt = Tree.IS_FILTHY;
            return true;
        }
        if (dataInput.get().isDirtyCalculation()) {
            hasDirt = Tree.IS_FILTHY;
            return true;
        }
        if (m_siteModel.isDirtyCalculation()) {
            hasDirt = Tree.IS_DIRTY;
            return true;
        }
        if (branchRateModel != null && branchRateModel.isDirtyCalculation()) {
            return true;
        }
        return treeInput.get().somethingIsDirty();
    }

    private void refreshLeafPartials() {
        BeerLikelihoodCore beer = (BeerLikelihoodCore) likelihoodCore;
        List<Node> leaves = treeInput.get().getExternalNodes();
        for (Node node : leaves) {
            int nodeId = node.getNr();
            likelihoodCore.setNodePartialsForUpdate(nodeId);
            beer.setCurrentNodePartials(nodeId, getLeafPartials(node));
        }
    }

    @Override
    public double calculateLogP() {
        if (updateLeafPartials) {
            refreshLeafPartials();
            updateLeafPartials = false;
        }
        return super.calculateLogP();
    }

    @Override
    protected void setPartials(Node node, int patternCount) {
        if (node.isLeaf()) {
            double[] partials = getLeafPartials(node);
            likelihoodCore.setNodePartials(node.getNr(), partials);
        } else {
            super.setPartials(node, patternCount);
        }
    }
}
