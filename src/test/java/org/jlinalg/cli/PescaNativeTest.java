/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class PescaNativeTest {
    @TempDir Path dir;
    private Path file(String n,String s)throws Exception{Path p=dir.resolve(n);Files.writeString(p,s);return p;}
    private static double[] log(double... values){return Arrays.stream(values).map(Math::log).toArray();}
    private int command(String dest,Path z1,Path z2,Path r1,Path r2,String... extra){
        var a=new ArrayList<>(List.of("posterior-exact","--zscore1",z1.toString(),"--zscore2",z2.toString(),
                "--ld1",r1.toString(),"--ld2",r2.toString(),"--sigmasq1","4","--sigmasq2","6","--totnsnp","3","--out",dir.resolve(dest).toString()));
        a.addAll(List.of(extra));return PescaNative.run(a.toArray(String[]::new),System.out,System.err);
    }
    @Test void singleMarkerHasFourAnalyticPosteriorProbabilities()throws Exception{
        double[] p={.6,.1,.2,.1};
        double a=Math.exp(.5*(4*1.5*1.5/5-Math.log(5)));
        double b=Math.exp(.5*(2*2.7*2.7/3-Math.log(3)));
        double[] raw={.6,.1*a,.2*b,.1*a*b};double total=Arrays.stream(raw).sum();
        var ba=PescaModel.logBayes(new double[]{1.5},new double[][]{{1}},4);
        var bb=PescaModel.logBayes(new double[]{-2.7},new double[][]{{1}},2);
        var fit=PescaModel.enumerate(ba,bb,log(p),1);assertEquals(Math.log(total),fit.logEvidence(),1e-14);
        for(int i=0;i<4;i++)assertEquals(raw[i]/total,fit.probabilities()[0][i],1e-14);
    }
    @Test void signedLdAndAlleleChangesPreserveModel()throws Exception{
        double[][] r={{1,.5},{.5,1}}, reversed={{1,-.5},{-.5,1}};
        double[] a=PescaModel.logBayes(new double[]{1,2},r,6), b=PescaModel.logBayes(new double[]{-1,2},reversed,6);
        assertArrayEquals(a,b,1e-14);
        // With two causal SNPs the source divides regional variance by two.
        // I+3R = [[4,1.5],[1.5,4]], determinant 13.75; z' adj(I+3R)z = 14.
        assertEquals(.5*(3*14/13.75-Math.log(13.75)),a[3],1e-13);
        assertNotEquals(a[3],PescaModel.logBayes(new double[]{-1,2},r,6)[3]);
    }
    @Test void zeroVarianceReturnsPriorsAndNaturalParametersAgree()throws Exception{
        var w=new ArrayList<String>();
        var f=PescaNative.priors(Map.of("f00","17","f01","0.6931471805599453","f10","1.0986122886681098","f11","0"),w);
        double[] p={1./12,2./12,3./12,6./12};assertArrayEquals(log(p),f,1e-14);
        var fit=PescaModel.enumerate(new double[8],new double[8],f,3);
        for(double[] row:fit.probabilities())assertArrayEquals(p,row,1e-14);
        assertEquals(64,fit.configurations());assertEquals(0,fit.logEvidence(),1e-14);
    }
    @Test void exactCliKeepsBothPopulationOrientationsAndDiagnosesMismatches()throws Exception{
        String header="SNP BP A2 A1 Z N\n";
        Path a=file("a",header+"rs1 5 C T 3 200\nrs2 7 A T 1 200\n");
        Path b=file("b",header+"rs1 5 T C -2 100\nrs2 7 A T 1.5 100\n");
        Path r1=file("ld1","1 0.4\n0.4 1\n"),r2=file("ld2","1 -0.2\n-0.2 1\n");
        assertEquals(0,command("ok",a,b,r1,r2));
        var lines=Files.readAllLines(dir.resolve("ok/posterior.tsv"));assertEquals(3,lines.size());
        assertTrue(lines.get(1).startsWith("rs1\t5\tC\tT\t3.0\tT\tC\t-2.0\t"));
        assertTrue(Files.readString(dir.resolve("ok/WARNINGS.md")).contains("multinomial defaults"));
        assertEquals(2,command("mixed",a,b,r1,r2,"--p00",".9"));
        file("b",header+"rs2 7 A T 1.5 100\nrs1 5 T C -2 100\n");
        assertEquals(2,command("bad",a,b,r1,r2));assertFalse(Files.exists(dir.resolve("bad/posterior.tsv")));
        assertEquals(3,command("skip",a,dir.resolve("absent"),r1,r2));
    }
    @Test void rejectsRankAmbiguityAndOversizedLoci()throws Exception{
        assertThrows(java.io.IOException.class,()->PescaModel.validateLd(new double[][]{{1,1},{1,1}},"A"));
        assertThrows(java.io.IOException.class,()->PescaModel.validateLd(new double[][]{{1,-.5},{-.6,1}},"B"));
        StringBuilder rows=new StringBuilder("SNP BP A0 A1 Z\n");
        for(int i=1;i<=11;i++)rows.append("v").append(i).append(" ").append(i).append(" A G 0\n");
        Path f=file("large",rows.toString()),r=file("r","1\n");
        assertEquals(2,command("too-large",f,f,r,r));assertFalse(Files.exists(dir.resolve("too-large/posterior.tsv")));
    }
}
