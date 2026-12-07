/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.junit.jupiter.api.Assertions.*;

class StaarNativeTest {
    @TempDir Path temp;
    private Path file(String name,String contents) throws IOException {
        return Files.writeString(temp.resolve(name),contents);
    }
    private int run(String... args) {
        try (var out=new PrintStream(new ByteArrayOutputStream())) {return StaarNative.run(args,out,out);}
    }
    @Test void outerCombinationsMatchTheSourceEndpointRules() {
        assertEquals(1,StaarScoreTest.cct(new double[]{0.001,1}));
        assertEquals(0,StaarScoreTest.cct(new double[]{0,0.7}));
        assertThrows(IllegalArgumentException.class,()->StaarScoreTest.cct(new double[]{1,0}));
        assertThrows(IllegalArgumentException.class,()->StaarScoreTest.cct(new double[]{0.1,Double.NaN}));
        assertEquals(2e-50,StaarScoreTest.cct(new double[]{1e-50,0.25}),1e-63);
    }
    @Test void sourceWeightFamiliesUseDifferentAnnotationTransformations() {
        var w=StaarScoreTest.weights(new double[]{0.005,0.001},new double[]{10,0},0);
        double beta=25*Math.pow(0.995,24);
        assertEquals(0.9*beta,w.burden()[0],1e-13);
        assertEquals(Math.sqrt(.9)*beta,w.skat()[0],1e-13);
        assertEquals(.9*beta*beta*.005*.995*Math.PI*Math.PI,w.acat()[0],1e-13);
        assertEquals(0,w.skat()[1]);
    }
    @Test void scoreTableReordersCovarianceDropsBoundaryAndRoundTrips() throws Exception {
        Path scores=file("scores","variant_id\tscore\tmaf\tmac\timpact\nv1\t2\t0.005\t10\t8\nv2\t-0.4\t0.007\t14\t2\nv3\t0\t0.01\t20\t0\n");
        Path cov=file("cov","variant_id\tv2\tv3\tv1\nv3\t0\t3\t0\nv1\t0.2\t0\t2\nv2\t1\t0\t0.2\n");
        Path s=temp.resolve("score"), c=temp.resolve("combine");
        assertEquals(0,run("score-test","--scores",scores.toString(),"--covariance",cov.toString(),"--model","gaussian","--residual-df","30","--out",s.toString()));
        assertEquals("v3\t0.01\tfalse",Files.readAllLines(s.resolve("eligibility.tsv")).get(3));
        var rows=Files.readAllLines(s.resolve("components.tsv"));
        assertEquals(19,rows.size());
        double burden=rows.stream().filter(v->v.contains("\tBurden\t1,1\t\tbaseline")).mapToDouble(v->Double.parseDouble(v.substring(v.lastIndexOf('\t')+1))).findFirst().orElseThrow();
        assertEquals(jdistlib.ChiSquare.cumulative(1.6*1.6/3.4,1,false,false),burden,1e-14);
        assertEquals(0,run("combine-components","--components",s.resolve("components.tsv").toString(),"--out",c.toString()));
        assertEquals(Files.readString(s.resolve("omnibus.tsv")),Files.readString(c.resolve("omnibus.tsv")));
    }
    @Test void gaussianAndMixedUseDifferentCommonVariantNulls() {
        double[] score={2,1}, maf={.04,.05}; double[][] cov={{2,.2},{.2,1}};
        var weights=StaarScoreTest.weights(maf,null,1);
        var gaussian=StaarScoreTest.test(score,cov,new int[]{11,20},weights,8);
        var mixed=StaarScoreTest.test(score,cov,new int[]{11,20},weights,0);
        assertNotEquals(gaussian.acatV(),mixed.acatV(),1e-4);
        assertEquals(gaussian.skat(),mixed.skat());
        assertEquals(gaussian.burden(),mixed.burden());
        var collapsed=StaarScoreTest.test(score,cov,new int[]{10,1},weights,8);
        assertEquals(collapsed.burden(),collapsed.acatV(),1e-12);
    }
    @Test void maskAdjustmentPreservesMissingGenesAndOriginalDenominators() throws Exception {
        String input="trait\tgene\tmask\tpval\tEAC\nT\tA\tm1\t0.01\t12\nT\tA\tm1\t0.01\t12\nT\tA\tm2\t0.4\t18\nT\tB\tm2\tNA\t11\nT\tB\tm1\t0.00003\t12\nT\tC\tm1\t0.03\t10\nT\tA\tm3\t0.001\t9\nU\tA\tm1\t0.05\t10\n";
        var results=file("p.tsv",input);
        Path dest=temp.resolve("correct");
        assertEquals(0,run("correct-masks","--results",results.toString(),"--out",dest.toString()));
        var rows=Files.readAllLines(dest.resolve("gene-tests.tsv"));
        assertEquals(List.of("T\tA\t2\t0.01\t0.02\t2\t0.04\ttrue","T\tB\t2\tNA\tNA\t2\tNA\tNA","T\tC\t1\t0.03\t0.03\t2\t0.06\tfalse","U\tA\t1\t0.05\t0.05\t1\t0.05\tfalse"),rows.subList(1,rows.size()));
        assertTrue(Files.readString(dest.resolve("WARNINGS.md")).contains("duplicate"));
        Path fixed=temp.resolve("fixed");
        assertEquals(0,run("correct-masks","--results",results.toString(),"--tested-genes","19388","--out",fixed.toString()));
        assertTrue(Files.readString(fixed.resolve("gene-tests.tsv")).contains("\t19388\t1.0\tfalse"));
    }
    @Test void certifiedAlleleCountBoundsCannotDecideUnknownEligibility() throws Exception {
        var in=file("bounds","gene\tmask\tpval\tobserved_snvs\nG\tM\t0.01\t10\n");
        Path pass=temp.resolve("pass"),fail=temp.resolve("fail");
        assertEquals(0,run("correct-masks","--results",in.toString(),"--eac-lower-bound-column","observed_snvs","--out",pass.toString()));
        assertTrue(Files.readString(pass.resolve("WARNINGS.md")).contains("lower bound"));
        Files.writeString(in,"H\tM\t0.02\t9\n",StandardOpenOption.APPEND);
        assertEquals(2,run("correct-masks","--results",in.toString(),"--eac-lower-bound-column","observed_snvs","--out",fail.toString()));
        assertFalse(Files.exists(fail.resolve("gene-tests.tsv")));
    }
    @Test void nearMeanSkatUsesTheOriginalMomentFallback() {
        var result=StaarScoreTest.test(new double[]{1,1},new double[][]{{1,0},{0,1}},
            new int[]{10,11},StaarScoreTest.weights(new double[]{.003,.007},null,1),0);
        assertTrue(result.momentFallback());
        assertEquals(Math.exp(-1),result.skat(),1e-14);
    }
    @Test void skipsMissingInputAndRejectsIncompleteCombinationsWithoutResults() throws Exception {
        Path missing=temp.resolve("missing"), invalid=temp.resolve("invalid");
        assertEquals(3,run("correct-masks","--results",temp.resolve("no-file").toString(),"--out",missing.toString()));
        assertTrue(Files.readString(missing.resolve("WARNINGS.md")).contains("Restore"));
        Path components=file("components",StaarComponents.COLUMNS+"G\tM\tSKAT\t1,25\t\tbaseline\tSKAT(1,25)\t0.1\n");
        assertEquals(2,run("combine-components","--components",components.toString(),"--out",invalid.toString()));
        assertFalse(Files.exists(invalid.resolve("omnibus.tsv")));
        assertTrue(Files.readString(invalid.resolve("WARNINGS.md")).contains("six"));
    }
}
