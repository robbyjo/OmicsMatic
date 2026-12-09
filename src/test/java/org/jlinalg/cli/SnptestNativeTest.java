/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import java.io.OutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import jdistlib.accelerator.ComputeBackend;
import org.jlinalg.compute.BackendContext;
import org.jlinalg.compute.BackendPolicy;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class SnptestNativeTest {
    @TempDir Path directory;
    private final ComputeBackend cpu = BackendContext.select(BackendPolicy.CPU).backend();

    private static SnptestLikelihood.Data data(boolean imputed, boolean includeCarrier) {
        int n = 300;
        double[][] x = new double[n][], gp = new double[n][3];
        double[] y = new double[n], c = includeCarrier ? new double[n] : null;
        Random rng = new Random(28);
        for (int i=0;i<n;i++) {
            int k = i%3, carrier = i%2;
            x[i] = includeCarrier ? new double[]{1,carrier} : new double[]{1};
            if (includeCarrier) c[i] = carrier;
            if (imputed) {
                Arrays.fill(gp[i],0.1); gp[i][k] = 0.8;
            } else gp[i][k]=1;
            double linear = -0.5+0.35*k+0.45*carrier-0.6*k*carrier;
            y[i] = rng.nextDouble() < 1/(1+Math.exp(-linear)) ? 1 : 0;
        }
        return new SnptestLikelihood.Data(x,y,gp,c);
    }

    @Test void observedScoreAndInformationMatchIndependentFiniteDifferences() {
        var d = data(true,true);
        double[] beta = {-0.3,0.44,0.58,-0.61};
        double step = 1e-5;
        var at = SnptestLikelihood.evaluate(d,beta,true);
        for (int k=0;k<beta.length;k++) {
            double[] lo = beta.clone(), hi=beta.clone();
            lo[k]-=step; hi[k]+=step;
            var lower = SnptestLikelihood.evaluate(d,lo,true); var upper=SnptestLikelihood.evaluate(d,hi,true);
            assertEquals((upper.value()-lower.value())/(2*step),at.score()[k],3e-7);
            for (int j=0;j<beta.length;j++) {
                assertEquals((lower.score()[j]-upper.score()[j])/(2*step),at.information()[k*beta.length+j],2e-7);
            }
        }
    }

    @Test void hardCallsMatchGroupedBinomialWithKnownExactSolution() throws Exception {
        // Exactly 8/24 cases among AA, 12/24 among AB, and 16/24 among BB.
        double[][] x = new double[72][1], gp = new double[72][3];
        double[] y = new double[72];
        for (int i=0;i<72;i++) {
            int g=i/24;
            x[i][0]=1; gp[i][g]=1; y[i]=i%24 < 8+4*g ? 1 : 0;
        }
        var d=new SnptestLikelihood.Data(x,y,gp,null);
        var nul=SnptestLikelihood.baseline(d,cpu);
        var fit=SnptestLikelihood.extend(d,nul,false,cpu);
        assertEquals(-72*Math.log(2),nul.logLikelihood(),1e-11);
        assertEquals(-Math.log(2),fit.coefficients()[0],1e-7);
        assertEquals(Math.log(2),fit.coefficients()[1],1e-7);
        assertEquals(Math.sqrt(3.0/32),fit.se(1),1e-7);
    }

    @Test void alleleReversalFlipsBothGeneticTermsAndPreservesNestedTests() throws Exception {
        var d=data(true,true);
        var base=SnptestLikelihood.baseline(d,cpu);
        var a=SnptestLikelihood.extend(d,base,false,cpu);
        var f=SnptestLikelihood.extend(d,a,true,cpu);
        double[][] rev=Arrays.stream(d.probability()).map(x->new double[]{x[2],x[1],x[0]}).toArray(double[][]::new);
        var r=new SnptestLikelihood.Data(d.design(),d.outcome(),rev,d.carrier());
        var ra=SnptestLikelihood.extend(r,base,false,cpu);
        var rf=SnptestLikelihood.extend(r,ra,true,cpu);
        assertEquals(a.logLikelihood(),ra.logLikelihood(),1e-9);
        assertEquals(f.logLikelihood(),rf.logLikelihood(),1e-9);
        for(int j=2;j<=3;j++) {
            assertEquals(-f.coefficients()[j],rf.coefficients()[j],1e-6);
            assertEquals(f.se(j),rf.se(j),1e-6);
        }
    }

    @Test void completeSeparationAndNullCollinearityNeverProduceFiniteInference() throws Exception {
        var d=data(false,false);
        for (int i=0;i<d.outcome().length;i++) d.outcome()[i]=d.probability()[i][2];
        var nul=SnptestLikelihood.baseline(d,cpu);
        assertThrows(SnptestLikelihood.FitFailure.class,()->SnptestLikelihood.extend(d,nul,false,cpu));
        for (int i=0;i<d.outcome().length;i++) d.design()[i]=new double[]{1,d.outcome()[i]};
        assertThrows(SnptestLikelihood.FitFailure.class,()->SnptestLikelihood.baseline(d,cpu));
        Arrays.fill(d.design(),new double[]{1,1});
        assertThrows(SnptestLikelihood.FitFailure.class,()->SnptestLikelihood.baseline(d,cpu));
    }

    @Test void typedOxfordFilesUseOneCompleteCaseMaskAndReportExcludedGenotypes() throws Exception {
        String samples="ID_1 ID_2 missing case site carrier\n0 0 0 B D C\n"
                +"s1 s1 0 1 b 1\ns2 s2 0 0 a 0\ns3 s3 0 NA a 0\ns4 s4 0 1 NA 0\n"
                +"s5 s5 0 1 b 0\ns6 s6 0 0 a 1\ns7 s7 0 1 a 1\n";
        Path path=Files.writeString(directory.resolve("typed.sample"),samples);
        var s=SnptestInputs.samples(path,"case",List.of("site"),"carrier",Set.of("s7","absent"));
        assertEquals(List.of("intercept","site=b","carrier"),s.columns());
        assertEquals(2,s.missing()); assertEquals(1,s.excluded()); assertEquals(1,s.unknownExclusions());
        var v=SnptestInputs.variant("chr2 id rs 100 A G 0.1 0 0  0 0 0.099  1 0 0  1 0 0  0 0.7 0  0 0 1  0 1 0",s,null);
        assertArrayEquals(new int[]{0,4,5},v.indices()); assertEquals(2,v.cases()); assertEquals(0.5,v.frequency());
        assertEquals(1,v.lowMass()); assertEquals(2,v.partialMass());
        assertArrayEquals(new double[]{1,1,1},v.data().design()[0]);
        assertArrayEquals(new double[]{1,1,0},v.data().design()[1]);
        assertArrayEquals(new double[]{1,0,1},v.data().design()[2]);
        assertThrows(java.io.IOException.class,()->SnptestInputs.variant("id bad 2 A G 1 0 0",s,null));
    }

    private int run(String prefix, String sample, String gen, String... extra) {
        var args=new ArrayList<>(List.of("newml","--out",directory.resolve(prefix).toString(),"--sample",sample,
                "--gen",gen,"--pheno","case","--chromosome","2"));
        args.addAll(List.of(extra));
        try(var sink=new PrintStream(OutputStream.nullOutputStream())) { return SnptestCli.run(args.toArray(String[]::new),sink,sink); }
    }

    @Test void outputPreservesSuccessfulVariantsAndExplainsSkippedOrBadInput() throws Exception {
        var d=data(false,true);
        var s=new StringBuilder("ID_1 ID_2 missing case c\n0 0 0 B C\n");
        var g=new StringBuilder("id rs 100 A C");
        var fixed=new StringBuilder("fixed . 200 C G");
        for(int i=0;i<d.outcome().length;i++) {
            s.append("s").append(i).append(" s").append(i).append(" 0 ").append((int)d.outcome()[i]).append(' ').append((int)d.carrier()[i]).append('\n');
            for(double p:d.probability()[i]) g.append(' ').append((int)p);
            fixed.append(" 1 0 0");
        }
        String sample=Files.writeString(directory.resolve("people.sample"),s).toString();
        Path gen=Files.writeString(directory.resolve("two.gen"),g+"\n"+fixed+"\n");
        assertEquals(0,run("good",sample,gen.toString(),"--interaction","c"));
        List<String> lines=Files.readAllLines(directory.resolve("good/results.tsv"));
        assertEquals(3,lines.size()); assertEquals(27,lines.get(0).split("\t").length);
        assertEquals("OK",lines.get(1).split("\t")[26]); assertEquals("CONSTANT_GENOTYPE",lines.get(2).split("\t")[26]);
        assertEquals("NA",lines.get(2).split("\t")[25]); assertTrue(Files.exists(directory.resolve("good/WARNINGS.md")));
        Path first=Files.writeString(directory.resolve("first.exclude"),"s0\ns1\n");
        Path second=Files.writeString(directory.resolve("second.exclude"),"s1\ns2\n");
        assertEquals(0,run("filtered",sample,gen.toString(),"--exclude-samples",first.toString(),"--exclude-samples",second.toString()));
        String[] kept=Files.readAllLines(directory.resolve("filtered/results.tsv")).get(1).split("\t");
        assertEquals(Integer.toString(d.outcome().length-3),kept[6]);
        assertEquals("OK",kept[26]);
        assertEquals(2,run("good",sample,gen.toString()));
        assertEquals(3,run("missing",sample,directory.resolve("absent.gen").toString()));
        Files.writeString(gen,g+"\nwrong width\n");
        assertEquals(2,run("bad",sample,gen.toString())); assertFalse(Files.exists(directory.resolve("bad/results.tsv")));
    }
}
