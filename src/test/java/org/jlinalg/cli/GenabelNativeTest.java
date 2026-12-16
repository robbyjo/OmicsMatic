/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class GenabelNativeTest {
    @TempDir Path temp;
    private Path file(String name,String data)throws Exception{return Files.writeString(temp.resolve(name),data);}
    private static double[][] intercept(int n){double[][] x=new double[n][1];for(double[] r:x)r[0]=1;return x;}
    private static double[][] twins(){return new double[][]{{1,1,0,0},{1,1,0,0},{0,0,1,.5},{0,0,.5,1}};}

    @Test void interiorFixedFitMatchesDirectBlockArithmetic() throws Exception {
        var warnings=new ArrayList<String>();
        var m=new GenabelGaussian(twins(),intercept(4),new double[]{1,3,2,5},warnings);
        var f=m.fit(.4);
        // Closed form for two 2x2 covariance blocks with off diagonals 0.4 and 0.2.
        double mu=((1+3)/1.4+(2+5)/1.2)/(2/1.4+2/1.2);
        assertEquals(mu,f.beta()[0],1e-8);
        var residual=m.residuals(f);
        double p0=(1-mu)-.4*(3-mu),p1=(3-mu)-.4*(1-mu);
        assertEquals(.6*p0/.84,residual.environmental()[0],1e-7);
        assertEquals(.6*p1/.84,residual.environmental()[1],1e-7);
        assertEquals(1/f.variance()/.84,m.inverse(f).getEntry(0,0),1e-7);
        assertTrue(warnings.stream().anyMatch(w->w.contains("eigenvalues")));
    }
    @Test void fixedZeroRetainsOriginalSampleVarianceAndUndefinedPlus() throws Exception {
        var m=new GenabelGaussian(twins(),intercept(4),new double[]{1,2,3,4},new ArrayList<>());
        var f=m.fit(0.);var r=m.residuals(f);
        assertEquals(5./3,f.variance(),1e-14);
        assertEquals(4*Math.log(5./3)+3,f.minimum(),1e-12);
        assertArrayEquals(r.raw(),r.environmental(),1e-13);
        assertTrue(Double.isNaN(r.grammarPlus()[0]));
    }
    @Test void identityMatrixIsUninformativeForFreeHeritability() throws Exception {
        double[][] identity={{1,0,0},{0,1,0},{0,0,1}};
        var m=new GenabelGaussian(identity,intercept(3),new double[]{1,3,2},new ArrayList<>());
        assertThrows(VariantScoreAnalysis.Unavailable.class,()->m.fit(null));
        assertEquals(2./3,m.fit(.5).variance(),1e-13);
        assertThrows(java.io.IOException.class,()->m.fit(1.1));
    }
    @Test void namedLowerTrianglePrecedesReorderingAndFactorsRetainMissingRows() throws Exception {
        var k=file("k.tsv","id\tc\tb\ta\td\te\nc\t.5\t99\t99\t99\t99\nb\t.1\t.5\t99\t99\t99\na\t.2\t.1\t.5\t99\t99\nd\t0\t0\t0\t.5\t99\ne\t0\t0\t0\t0\t.5\n");
        var ph=file("ph.tsv","id\ty\tbatch\na\t1\t1\nb\t5\t2\nc\t2\t1\nd\tNA\t2\ne\t2\t2\n");
        var opts=new String[]{"polygenic","--phenotypes",ph.toString(),"--trait","y","--covariates","batch","--factors","batch","--kinship",k.toString(),"--kinship-format","genabel-lower","--fix-h2",".25","--out",temp.resolve("fit").toString()};
        assertEquals(0,GenabelNative.run(opts,System.out,System.err));
        assertTrue(Files.readString(temp.resolve("fit/residuals.tsv")).contains("d\tFALSE\tNA\tNA\tNA"));
        assertTrue(Files.readString(temp.resolve("fit/fixed-effects.tsv")).contains("batch2"));
        assertEquals(.4,GenabelData.relationship(Map.of("kinship",k.toString(),"kinship-format","genabel-lower"),List.of("a","c"))[0][1]);
        assertThrows(java.io.IOException.class,()->GenabelData.relationship(Map.of("kinship",k.toString()),List.of("a","c")));
    }
    @Test void pedigreeUsesAdditiveFullSiblingRelationship() throws Exception {
        var p=file("ped.tsv","id\tsire\tdam\na\tp\tm\nb\tp\tm\np\t0\t0\nm\t0\t0\n");
        var a=GenabelData.relationship(Map.of("pedigree",p.toString()),List.of("a","b","m"));
        assertArrayEquals(new double[]{1,.5,.5},a[0]);
    }
    @Test void rankDeficientAndInvariantDesignsHaveNoFit() {
        var x=new double[][]{{1,1},{1,1},{1,1},{1,1}};
        assertThrows(VariantScoreAnalysis.Unavailable.class,()->new GenabelGaussian(twins(),x,new double[]{1,2,3,4},new ArrayList<>()));
        assertThrows(VariantScoreAnalysis.Unavailable.class,()->new GenabelGaussian(twins(),intercept(4),new double[]{1,1,1,1},new ArrayList<>()));
        double[][] exact={{1,0},{1,1},{1,2},{1,3}};
        assertThrows(VariantScoreAnalysis.Unavailable.class,()->new GenabelGaussian(twins(),exact,new double[]{5,7,9,11},new ArrayList<>()));
    }
}
