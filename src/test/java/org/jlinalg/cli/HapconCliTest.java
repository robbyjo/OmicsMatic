/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import org.apache.commons.math3.util.CombinatoricsUtils;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class HapconCliTest {
    @TempDir Path dir;
    private static final String HEADER="pos\tmap\tref\talt\tref_count\talt_count\tcontam_alt_freq\thaplotypes\n";

    private static HapconModel.Site site(long pos,double map,int r,int a,double af,String bits) {
        long[] words=new long[(bits.length()+63)/64];
        int ones=0;
        for (int j=0;j<bits.length();j++) if (bits.charAt(j)=='1') { words[j/64]|=1L<<(j%64);ones++; }
        return HapconModel.Site.of(new HaprohInference.Marker(pos,map,words,ones,a,r+a),af);
    }
    private static double emission(HapconModel.Site s,int h,double c,double err,double copy) {
        double total=0;
        int a=s.marker().observed(),r=s.marker().depth()-a;
        for (int y=0;y<=1;y++) {
            double p=(1-c)*(y==1?1-err:err)+c*(s.contaminantFrequency()*(1-err)+(1-s.contaminantFrequency())*err);
            double weight=(s.marker().allele(h)==(y==1))?1-copy:copy;
            total+=weight*CombinatoricsUtils.binomialCoefficientDouble(a+r,a)*Math.pow(p,a)*Math.pow(1-p,r);
        }
        return total;
    }
    @Test void matchesExhaustiveEnumerationAndBothGeneticMapGapBounds() {
        var sites=List.of(site(1,0,0,20,.78,"101"),site(2,0,3,1,.2,"001"),site(3,.8,1,4,.7,"110"));
        var model=new HapconModel(sites,3,.009,.034,85);
        for (double c:new double[]{0,.011,.18,.5}) {
            double pathSum=0;
            for(int h0=0;h0<3;h0++) for(int h1=0;h1<3;h1++) for(int h2=0;h2<3;h2++) {
                double first=Math.exp(-85e-10),second=Math.exp(-85*.05);
                double p01=(1-first)/3+(h0==h1?first:0);
                double p12=(1-second)/3+(h1==h2?second:0);
                pathSum+=p01*p12*emission(sites.get(1),h1,c,.009,.034)*emission(sites.get(2),h2,c,.009,.034)/3;
            }
            assertEquals(Math.log(pathSum),model.logLikelihood(c),1e-12);
        }
    }
    @Test void estimatesAnalyticInteriorAndCountUncertainty() {
        var m=new HapconModel(List.of(site(1,0,1,0,1,"00"),site(2,.001,80,20,1,"00")),2,.001,0,300);
        var f=m.fit(16);
        double expected=(.2-.001)/.998;
        assertEquals("interior",f.status());assertEquals(expected,f.contamination(),1e-7);
        double sd=Math.sqrt(.2*.8/100)/.998;
        assertEquals(expected-1.96*sd,f.lower95(),1e-6);assertEquals(expected+1.96*sd,f.upper95(),1e-6);
    }
    @Test void reportsBothBoundariesFlatProfilesAndExtremeDepth() {
        var first=site(1,0,0,99,0,"10");
        var lower=new HapconModel(List.of(first,site(2,.001,5000,0,1,"00")),2,.01,0,300).fit(10);
        assertEquals("lower-bound",lower.status());assertTrue(lower.lower95()<0 && lower.upper95()>0);
        var upper=new HapconModel(List.of(first,site(2,.001,0,5000,1,"00")),2,.01,0,300).fit(10);
        assertEquals(.5,upper.contamination());assertTrue(Double.isFinite(upper.logLikelihood()));
        var flat=new HapconModel(List.of(first,site(2,.001,5,2,0,"00")),2,.01,0,300).fit(10);
        assertEquals("uninformative",flat.status());assertTrue(Double.isNaN(flat.contamination()));
    }
    private int run(String...args) {
        try(var out=new PrintStream(new ByteArrayOutputStream())) {return HapconCli.run(args,out,out);}
    }
    @Test void readsGzipIgnoresZeroCoverageAndReportsAppliedFlankError() throws Exception {
        Path sites=dir.resolve("s.tsv.gz");
        try(var gz=new GZIPOutputStream(Files.newOutputStream(sites))) {
            gz.write((HEADER+"1\t0\tA\tC\t1\t0\t0.5\t01\n2\t0.02\tG\tT\t0\t0\t1\t11\n3\t0.04\tT\tA\t2\t1\t0.25\t10\n").getBytes());
        }
        Path out=dir.resolve("output");
        assertEquals(0,run("estimate","--sites",sites.toString(),"--out",out.toString(),"--error","0","--grid","4"));
        String[] fields=Files.readAllLines(out.resolve("estimate.tsv")).get(1).split("\t");
        assertEquals("2",fields[5]);assertEquals("1",fields[6]);assertEquals("1",fields[7]);
        assertEquals(.001/3,Double.parseDouble(fields[13]),1e-15);
        assertEquals(6,Files.readAllLines(out.resolve("likelihood.tsv")).size());assertTrue(Files.exists(out.resolve("WARNINGS.md")));
    }
    @Test void rejectsMalformedRepeatAndInconsistentReferenceAndSkipsUncoveredInput() throws Exception {
        String first="1\t0\tA\tC\t1\t0\t0.3\t01\n";
        int i=0;
        for(String second:List.of("1\t.1\tA\tT\t1\t0\t.2\t10","2\t0\tC\tC\t1\t0\t.2\t10",
                "2\t0\tT\tA\t1\t0\t1.2\t11","2\t0\tT\tA\t1\t0\t.2\t0?","2\t0\tT\tA\t1\t0\t.2\t001")){
            Path p=dir.resolve("bad"+i);Files.writeString(p,HEADER+first+second+"\n");
            Path out=dir.resolve("err"+i++);assertEquals(2,run("estimate","--sites",p.toString(),"--out",out.toString(),"--error",".01"));
            assertFalse(Files.exists(out.resolve("estimate.tsv")));
        }
        Path p=dir.resolve("single");Files.writeString(p,HEADER+first);
        assertEquals(3,run("estimate","--sites",p.toString(),"--out",dir.resolve("s").toString(),"--error",".01"));
    }
}
