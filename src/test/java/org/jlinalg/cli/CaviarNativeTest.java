/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.List;
import org.jlinalg.finemap.CaviarFineMapping;
import org.jlinalg.finemap.CaviarFineMapping.Version;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class CaviarNativeTest {
    @TempDir Path dir;
    @Test void independentVariantsMatchExplicitMixtureIncludingTheNull() throws IOException {
        double[] z={1.5, -2, .4};
        double[][] ld={{1,0,0},{0,1,0},{0,0,1}};
        for (Version version:Version.values()) {
            double gamma=.2, d=version.variance();
            double[] single=Arrays.stream(z).map(x->Math.exp(.5*d*x*x/(1+d))/Math.sqrt(1+d)).toArray();
            double[] mass=new double[8], observed=new double[8];
            int limit=2;
            for(int mask=0; mask<8; mask++) {
                int k=Integer.bitCount(mask);
                if(k>limit) continue;
                double w=Math.pow(gamma,k)*Math.pow(1-gamma,z.length-k);
                for(int j=0;j<z.length;j++) if((mask&(1<<j))!=0) w*=single[j];
                mass[mask]=w;
            }
            double total=Arrays.stream(mass).sum();
            var fit=CaviarFineMapping.fit(z,ld,limit,gamma,.6,version,7,(ix,bf,p)->{
                int mask=0;
                for(int i:ix) mask|=1<<i;
                observed[mask]=p;
            });
            assertEquals(Math.log(total),fit.logEvidence(),1e-13);
            int chosen=0;
            for(var m:fit.markers()) if(m.selected()) chosen|=1<<m.index();
            double covered=0;
            for(int mask=0;mask<8;mask++) {
                assertEquals(mass[mask]/total,observed[mask],1e-14);
                if((mask&~chosen)==0) covered+=mass[mask];
            }
            for(var m:fit.markers()) {
                double sum=0;
                for(int mask=0;mask<8;mask++) if((mask&(1<<m.index()))!=0) sum+=mass[mask];
                assertEquals(sum/total,m.causalPosterior(),1e-14);
            }
            assertEquals(covered/total,fit.allCausalInSet(),1e-14);
            assertEquals((covered-mass[0])/(total-mass[0]),fit.allCausalInSetGivenNonempty(),1e-14);
            assertNotEquals(fit.selectedSetWeight(),fit.allCausalInSetGivenNonempty(),1e-6);
            assertEquals(mass[0]/total,fit.countPosterior().get(0),1e-14);
            assertEquals(7,fit.configurations().intValueExact());
        }
    }
    @Test void recodingAllelesPreservesEveryMarginalAndConfiguration() throws IOException {
        double[][] a={{1,.35,-.2},{.35,1,.1},{-.2,.1,1}}, b={{1,-.35,-.2},{-.35,1,-.1},{-.2,-.1,1}};
        var first=CaviarFineMapping.fit(new double[]{2,-2.1,.9},a,3,.1,.9,Version.V2_2,0,null);
        var second=CaviarFineMapping.fit(new double[]{2,2.1,.9},b,3,.1,.9,Version.V2_2,0,null);
        assertEquals(first.markers(),second.markers());
        assertEquals(first.countPosterior(),second.countPosterior());
        assertEquals(first.logEvidence(),second.logEvidence());
    }
    @Test void versionControlsRidgeAndTiedBoundaryIsExplicit() throws IOException {
        double[][] singular={{1,1},{1,1}};
        for(Version v:Version.values()) {
            var r=CaviarFineMapping.fit(new double[]{2,2},singular,1,.01,.4,v,0,null);
            assertEquals(v==Version.V2_0?.1:.01,r.addedToDiagonal());
            assertTrue(r.tiedBoundary());assertTrue(r.markers().get(0).selected());
            assertEquals(.5,r.allCausalInSetGivenNonempty(),1e-14);
            assertThrows(IllegalArgumentException.class,()->CaviarFineMapping.fit(new double[]{2,2},singular,2,.01,.95,v,3,null));
        }
    }
    private int run(String... args) {
        var stream=new PrintStream(new ByteArrayOutputStream());
        return CaviarCli.run(args,stream,stream);
    }
    @Test void commandPublishesOnlyCompleteResultsAndActionableDiagnostics() throws IOException {
        Path z=Files.writeString(dir.resolve("z"),"rsid z\na 2\nb 0\nc -1\n");
        Path ld=Files.writeString(dir.resolve("ld"),"rsid a b c\na 1 .2 -.4\nb .2 1 .1\nc -.4 .1 1\n");
        var opts=List.of("finemap","--z",z.toString(),"--ld",ld.toString(),"--alignment","ids","--profile","p104","--configurations","true","--out");
        for(String name:List.of("good","budget","ineligible","absent")) {
            var args=new java.util.ArrayList<>(opts); Path out=dir.resolve(name);args.add(out.toString());
            if(name.equals("budget")) args.addAll(List.of("--max-configurations","2"));
            if(name.equals("ineligible")) Files.writeString(z,"a 1.99\nb 0\nc -1\n");
            if(name.equals("absent")) Files.delete(z);
            int expected=name.equals("good")?0:name.equals("budget")?2:3;
            assertEquals(expected,run(args.toArray(String[]::new)));
            assertTrue(Files.isRegularFile(out.resolve("WARNINGS.md")));
            assertEquals(expected==0,Files.exists(out.resolve("posterior.tsv")));
            assertEquals(expected==0,Files.exists(out.resolve("configurations.tsv")));
            if(expected==0) {
                assertEquals(4,Files.readAllLines(out.resolve("configurations.tsv")).size());
                assertEquals(3,Files.readAllLines(out.resolve("posterior.tsv")).size());
                assertTrue(Files.readAllLines(out.resolve("configurations.tsv")).get(1).startsWith("\t0\t0.0\t"));
            } else assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(expected==2?"FAIL2":"SKIP3"));
        }
    }
    @Test void numericallyUnresolvableNormalizationFailsExplicitly() {
        double[][] ld={{1,0},{0,1}};
        assertThrows(ArithmeticException.class,()->CaviarFineMapping.fit(new double[]{1e12,1e12},ld,1,.1,.9,Version.V2_2,0,null));
    }
}
