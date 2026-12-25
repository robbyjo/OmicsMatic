/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;

import org.jlinalg.cli.WilcoxLikelihood.Counts;
import org.jlinalg.cli.WilcoxLikelihood.Pair;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

final class WilcoxLikelihoodTest {
    @TempDir Path temp;
    private int sequence;

    // Mean exposure (0 + .5 + 1 + 3*1.5)/6 = 1. The denominator is exactly exp(beta).
    private static final Counts CONTROL = new Counts(1,1,1,3,1,0,0,0);
    private static final Counts CASE = new Counts(1,1,1,3,0,0,1,0);
    private static final Counts FH_CONTROL = new Counts(1,1,1,3,0,1,0,0);
    private static final Counts FH_CASE = new Counts(1,1,1,3,0,0,0,1);

    private static WilcoxLikelihood model(Counts female, Counts male) {
        return new WilcoxLikelihood(new Pair(female,male));
    }

    @Test void zeroCarriersGivePriorMomentsAndOneBayesFactor() {
        var empty=model(new Counts(150,0,20,0,0,0,0,0),null);
        var r=empty.moments(2.4);
        assertEquals(0,r.logBF(),0);
        assertEquals(1/2.4,r.beta(),1e-14);
        assertEquals(2.4/1.4,r.rr(),1e-14);
        assertEquals(0,r.increment(),0);
        assertEquals(Double.POSITIVE_INFINITY,empty.moments(1).rr());
    }

    @Test void exponentialTiltingGivesClosedFormAtBothRateEndpoints() {
        // With one control carrier L(beta)=exp(-beta), so beta | data ~ Exp(eta+1).
        var m=model(CONTROL,null);
        for (double eta:new double[]{.05,.75,1,2.4,50}) {
            var r=m.moments(eta);
            assertEquals(Math.log(eta/(eta+1)),r.logBF(),2e-11);
            assertEquals(r.logBF(),m.logBF(eta),1e-13);
            assertEquals(1/(eta+1),r.beta(),2e-11);
            assertEquals((eta+1)/eta,r.rr(),2e-10);
            assertTrue(Double.isFinite(r.increment()) && r.increment()>0);
        }
    }

    @Test void neutralNonemptyLikelihoodIncludesTheAnalyticTailAndDivergentMoments() {
        var m=model(CASE,null);
        for (double eta:new double[]{.05,1,1.000001,2.4}) {
            var r=m.moments(eta);
            assertEquals(0,r.logBF(),2e-11);
            assertEquals(1/eta,r.beta(),1e-9);
            if (eta<=1) {
                assertEquals(Double.POSITIVE_INFINITY,r.rr());
                assertEquals(Double.POSITIVE_INFINITY,r.increment());
            } else {
                assertEquals(eta/(eta-1),r.rr(),1e-10*r.rr());
                assertTrue(Double.isFinite(r.increment()));
            }
        }
    }

    @Test void familyHistoryAndSexFactorsMultiplyBeforeIntegration() {
        double t=Math.log(2);
        assertEquals(Math.log(.75),FH_CONTROL.logLR(t),1e-14);
        assertEquals(Math.log(1.25),FH_CASE.logLR(t),1e-14);
        var both=model(FH_CONTROL,CONTROL);
        assertEquals(Math.log(.375),both.logLR(t),1e-14);
        // The same beta applies to both strata. Integrate .5*(exp(-beta)+exp(-2*beta)).
        double eta=2.4, bf=.5*(eta/(eta+1)+eta/(eta+2));
        var r=both.moments(eta);
        assertEquals(Math.log(bf),r.logBF(),2e-12);
        assertEquals(.5*eta*(1/Math.pow(eta+1,2)+1/Math.pow(eta+2,2))/bf,r.beta(),2e-12);
        assertEquals(.5*(1+eta/(eta+1))/bf,r.rr(),2e-12);
        assertEquals(Math.log(bf),model(CONTROL,FH_CONTROL).logBF(eta),2e-12);
    }

    @Test void familialRiskUsesFemaleCarrierFrequencyAndBothCaseGroups() {
        var counts=new Counts(1,1,1,3,1,0,1,0);
        // At RR=2 the adjusted allele frequency is 2 / (2 * (2 + 2*4)).
        assertEquals(.1/(1.2*1.2),counts.frrIncrement(Math.log(2)),1e-14);
        assertEquals(0,counts.frrIncrement(0),0);
        assertTrue(Double.isNaN(model(null,counts).moments(2.4).increment()));
        assertTrue(model(counts,null).moments(2.4).increment()>0);
    }

    @Test void invalidStrataAndPriorRatesAreRejected() {
        assertThrows(IllegalArgumentException.class,()->new Counts(1,0,1,0,2,0,0,0));
        assertThrows(IllegalArgumentException.class,()->new Counts(1,0,1,0,0,0,-1,0));
        assertThrows(IllegalArgumentException.class,()->new Counts(1,0,0,0,0,0,0,0));
        assertThrows(IllegalArgumentException.class,()->model(null,null));
        var m=model(CASE,null);
        for (double eta:new double[]{Double.NaN,0,.049,50.01,Double.POSITIVE_INFINITY})
            assertThrows(IllegalArgumentException.class,()->m.logBF(eta));
    }

    private static void probabilities(double[] p) {
        assertEquals(4,p.length);
        assertEquals(1,Arrays.stream(p).sum(),2e-12);
        for (double v:p) assertTrue(v>=0 && v<=1);
    }

    @Test void balancedFactorialEvidenceHasIndependentPriorAndPosteriors() {
        double h=Math.log(4);
        double[] a={h,h,-h,-h}, b={h,-h,h,-h};
        var fit=WilcoxJoint.fit(a,b);
        assertArrayEquals(new double[]{.25,.25,.25,.25},fit.pi(),1e-10);
        assertEquals(fit.nullLogLik(),fit.logLik(),1e-11);
        assertEquals(0,fit.statistic(),1e-11);
        assertEquals(1,fit.p(),1e-6);
        assertArrayEquals(new double[]{.04,.16,.16,.64},fit.posterior()[0],1e-10);
        assertArrayEquals(new double[]{.16,.64,.04,.16},fit.posterior()[1],1e-10);
        for (double[] row:fit.posterior()) probabilities(row);
        assertEquals(fit.logLik(),WilcoxJoint.profile(a,b),1e-10);
    }

    @Test void freeModelCanDropTwoStatesWithoutOverflow() {
        double[] a={-1000,1000};
        var fit=WilcoxJoint.fit(a,a);
        assertArrayEquals(new double[]{.5,0,0,.5},fit.pi(),1e-10);
        assertEquals(2000-2*Math.log(2),fit.logLik(),1e-10);
        assertEquals(2000-4*Math.log(2),fit.nullLogLik(),1e-10);
        assertEquals(4*Math.log(2),fit.statistic(),1e-10);
        assertTrue(fit.p()>0 && fit.p()<1);
        assertArrayEquals(new double[]{1,0,0,0},fit.posterior()[0],1e-12);
        assertArrayEquals(new double[]{0,0,0,1},fit.posterior()[1],1e-12);
        assertEquals(fit.logLik(),WilcoxJoint.profile(a,a),1e-10);
    }

    @Test void fixedMarginsReachBothFrechetBounds() {
        double[] a={-3,3}, b={3,-3};
        var upper=WilcoxJoint.fixed(a,a,.7,.2);
        var lower=WilcoxJoint.fixed(a,b,.8,.65);
        assertArrayEquals(new double[]{.3,.5,0,.2},upper.pi(),1e-12);
        assertArrayEquals(new double[]{0,.35,.2,.45},lower.pi(),1e-12);
        assertEquals(lower.logLik(),WilcoxJoint.profile(a,b,.8,.65),1e-12);
        for (var result:List.of(upper,lower)) {
            probabilities(result.pi());
            assertTrue(result.logLik()>result.nullLogLik());
            for (double[] row:result.posterior()) probabilities(row);
        }
    }

    @Test void uninformativeMarginUsesTheIndependentMaximizer() {
        double[] a={-5,5,1,3,-2}, b=new double[a.length];
        var fit=WilcoxJoint.fit(a,b);
        assertEquals(fit.nullLogLik(),WilcoxJoint.profile(a,b),1e-11);
        assertEquals(0,fit.statistic(),1e-11);
        assertArrayEquals(new double[]{.42,.18,.28,.12},WilcoxJoint.fixed(a,b,.3,.4).pi(),1e-12);
        assertThrows(IllegalArgumentException.class,()->WilcoxJoint.fit(a,new double[1]));
        assertThrows(IllegalArgumentException.class,()->WilcoxJoint.fixed(a,b,1.01,.5));
        assertThrows(IllegalArgumentException.class,()->WilcoxJoint.fit(new double[]{0},new double[]{Double.NaN}));
    }

    private static final String HEADER="trait\tgene\tstratum\tn0\tn1\tn2\tn3\tc0\tc1\tc2\tc3\n";
    private static final String A="first\tA\tF\t1\t1\t1\t3\t1\t0\t0\t0\n";
    private static final String B="first\tB\tF\t1\t1\t1\t3\t0\t0\t0\t0\n";
    private static final String[] PRIOR={"--alpha","0.12","--eta","2.4"};

    private Path invoke(int expected,String data,String... options) throws IOException {
        Path input=temp.resolve("in-"+(++sequence)+".tsv");
        Path output=temp.resolve("out-"+sequence);
        if (data!=null) Files.writeString(input,data,StandardCharsets.UTF_8);
        var args=new ArrayList<>(List.of("likelihood","--input",input.toString(),"--out",output.toString()));
        args.addAll(List.of(options));
        var log=new ByteArrayOutputStream();
        try (var stream=new PrintStream(log,true,StandardCharsets.UTF_8)) {
            assertEquals(expected,BurdenTableCli.run(args.toArray(String[]::new),stream,stream),log::toString);
        }
        if (expected!=0) {
            String marker=expected==3 ? "SKIP3" : "FAIL2";
            assertTrue(log.toString().contains(marker),log::toString);
            assertTrue(Files.readString(output.resolve("WARNINGS.md")).contains(marker));
            try (var paths=Files.list(output)) {
                assertFalse(paths.anyMatch(p->p.toString().endsWith(".tsv")),"Partial results after failure");
            }
        }
        assertTrue(Files.readString(output.resolve("analysis-status.json")).contains("\"exit_code\":"+expected));
        return output;
    }

    @Test void suppliedPriorComputesGenePosteriorAndConditionalMeans() throws IOException {
        Path d=invoke(0,HEADER+A+B,PRIOR);
        try (var table=AnalysisFileSupport.open(d.resolve("genes.tsv"),"gene","logBF","posterior")) {
            var rows=table.getRecords();
            assertEquals(2,rows.size());
            var x=rows.stream().filter(r->r.get("gene").equals("A")).findFirst().orElseThrow();
            double bf=2.4/3.4;
            assertEquals(.12,Double.parseDouble(x.get("alpha")),1e-14);
            assertEquals(2.4,Double.parseDouble(x.get("eta")),1e-14);
            assertEquals(Math.log(bf),Double.parseDouble(x.get("logBF")),1e-11);
            assertEquals(.12*bf/(.88+.12*bf),Double.parseDouble(x.get("posterior")),1e-11);
            assertEquals(1/3.4,Double.parseDouble(x.get("Ebeta")),1e-11);
            assertEquals(3.4/2.4,Double.parseDouble(x.get("ERR")),1e-11);
            double lambda=Double.parseDouble(x.get("lambda"));
            assertTrue(lambda>1);
            assertEquals(100*Math.log(lambda)/Math.log(2),Double.parseDouble(x.get("percentFRR")),1e-10);
            var neutral=rows.stream().filter(r->r.get("gene").equals("B")).findFirst().orElseThrow();
            assertEquals(.12,Double.parseDouble(neutral.get("posterior")),1e-13);
            assertEquals(1,Double.parseDouble(neutral.get("lambda")),1e-13);
        }
        assertTrue(Files.readString(d.resolve("summary.tsv")).contains("supplied"));
    }

    @Test void jointFitRejectsMismatchedGeneUniverses() throws IOException {
        invoke(2,HEADER+A+B+A.replace("first","second"),"--mode","full");
    }

    @Test void duplicateStrataAndUnpairedPriorsFailWithoutResultTables() throws IOException {
        invoke(2,HEADER+A+A,PRIOR);
        invoke(2,HEADER+A+B,"--alpha","0.12");
        invoke(2,HEADER+A+B,"--alpha","0.12","--eta","0");
    }

    @Test void missingInputSkipsWithoutResultTables() throws IOException {
        invoke(3,null,PRIOR);
    }
}
