package lbdcoala.beast.evolution.likelihood;

import beast.base.core.Description;

/**
 * Kept so that existing XML files naming TreeLikelihoodWithErrorFast still run.
 * The lazy tip-partial update now lives in {@link TreeLikelihoodWithError},
 * so the two classes behave identically.
 *
 * Modelled after Phylonco's TreeLikelihoodWithErrorFast (Chen et al. 2022).
 */
@Description("Tree likelihood with GT16 error model (same as TreeLikelihoodWithError)")
public class TreeLikelihoodWithErrorFast extends TreeLikelihoodWithError {
}
