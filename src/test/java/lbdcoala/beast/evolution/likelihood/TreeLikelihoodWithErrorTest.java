package lbdcoala.beast.evolution.likelihood;

import beast.base.evolution.alignment.Alignment;
import beast.base.evolution.alignment.Sequence;
import beast.base.evolution.likelihood.TreeLikelihood;
import beast.base.evolution.sitemodel.SiteModel;
import beast.base.evolution.substitutionmodel.Frequencies;
import beast.base.evolution.tree.Tree;
import beast.base.evolution.tree.TreeParser;
import beast.base.inference.parameter.RealParameter;
import lbdcoala.beast.evolution.datatype.NucleotideDiploid16;
import lbdcoala.beast.evolution.errormodel.GT16ErrorModel;
import lbdcoala.beast.evolution.substitutionmodel.GT16;
import org.junit.BeforeClass;
import org.junit.Test;

import static org.junit.Assert.*;

public class TreeLikelihoodWithErrorTest {

    /** Register BEAST services (data types etc.) from the version.xml files
     *  listed in the system property lbdcoala.version.files (set by build.xml). */
    @BeforeClass
    public static void registerServices() {
        String files = System.getProperty("lbdcoala.version.files", "version.xml");
        for (String f : files.split(java.io.File.pathSeparator))
            if (!f.isEmpty()) beast.pkgmgmt.BEASTClassLoader.addServices(f);
    }

    static final String[] SEQ = {"05AF0M1RSK", "05AF5M1R0K", "0AAF5W1RSY", "05FF5M6R0K"};

    Alignment alignment() {
        Alignment a = new Alignment();
        java.util.List<Sequence> seqs = new java.util.ArrayList<>();
        for (int i = 0; i < SEQ.length; i++) seqs.add(new Sequence("t" + i, SEQ[i]));
        a.initByName("sequence", seqs, "userDataType", new NucleotideDiploid16());
        return a;
    }

    SiteModel siteModel() {
        RealParameter nuc = new RealParameter("1 1 1 1 1 1");
        nuc.initByName("keys", "AC AG AT CG CT GT");
        Frequencies fr = new Frequencies();
        fr.initByName("frequencies", new RealParameter(
                "0.0625 0.0625 0.0625 0.0625 0.0625 0.0625 0.0625 0.0625 " +
                "0.0625 0.0625 0.0625 0.0625 0.0625 0.0625 0.0625 0.0625"));
        GT16 gt = new GT16();
        gt.initByName("nucRates", nuc, "frequencies", fr);
        SiteModel sm = new SiteModel();
        sm.initByName("substModel", gt);
        return sm;
    }

    Tree tree(Alignment a) {
        TreeParser t = new TreeParser();
        t.initByName("taxa", a, "newick", "((t0:0.2,t1:0.2):0.3,(t2:0.4,t3:0.4):0.1);",
                     "IsLabelledNewick", true, "adjustTipHeights", false);
        return t;
    }

    double logL(double d, double e) {
        Alignment a = alignment();
        GT16ErrorModel em = new GT16ErrorModel();
        em.initByName("delta", new RealParameter(Double.toString(d)),
                      "epsilon", new RealParameter(Double.toString(e)),
                      "datatype", new NucleotideDiploid16());
        TreeLikelihoodWithError tl = new TreeLikelihoodWithError();
        tl.initByName("data", a, "tree", tree(a), "siteModel", siteModel(), "errorModel", em);
        return tl.calculateLogP();
    }

    /** With no errors the error model reduces to the standard tip likelihoods. */
    @Test
    public void noErrorEqualsPlainTreeLikelihood() {
        Alignment a = alignment();
        TreeLikelihood plain = new TreeLikelihood();
        plain.initByName("data", a, "tree", tree(a), "siteModel", siteModel(),
                         "useAmbiguities", true);
        assertEquals(plain.calculateLogP(), logL(0.0, 0.0), 1e-9);
    }

    /** Changing delta after initialisation updates the tip partials. */
    @Test
    public void tipsFollowErrorParameters() {
        Alignment a = alignment();
        RealParameter d = new RealParameter("0.05");
        GT16ErrorModel em = new GT16ErrorModel();
        em.initByName("delta", d, "epsilon", new RealParameter("0.01"),
                      "datatype", new NucleotideDiploid16());
        TreeLikelihoodWithError tl = new TreeLikelihoodWithError();
        tl.initByName("data", a, "tree", tree(a), "siteModel", siteModel(), "errorModel", em);
        tl.calculateLogP();
        d.setValue(0.3);
        em.requiresRecalculation();
        // the likelihood sees its error model as dirty in a real MCMC step; emulate it
        java.lang.reflect.Field f;
        try {
            f = TreeLikelihoodWithError.class.getDeclaredField("updateLeafPartials");
            f.setAccessible(true);
            f.setBoolean(tl, true);
        } catch (ReflectiveOperationException ex) { throw new RuntimeException(ex); }
        assertEquals(logL(0.3, 0.01), tl.calculateLogP(), 1e-9);
    }
}
