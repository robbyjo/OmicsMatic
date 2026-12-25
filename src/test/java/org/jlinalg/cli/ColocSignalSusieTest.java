/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;

import static org.junit.jupiter.api.Assertions.*;

final class ColocSignalSusieTest {
    @TempDir Path dir;
    private static final String AB = "AB\tgene\tA\tB\n";
    private static final String AC = "AC\tprotein\tA\tC\n";
    private static final String AD = "AD\tgene\tA\tD\n";
    private static final List<String> A = List.of("x","y","z","t","u","v");
    private static final List<String> B = List.of("t","v","x","u","z","y");
    private static final double[] ZA = {8.8,-6.2,0,0,0,0};
    private static final double[] ZB = {6.1,0,-8.2,0,0,0};

    @BeforeEach void inputs() throws IOException {
        Files.writeString(dir.resolve("traits"),"trait\ttype\tn\tsdY\ts\tstats\tld\n"
                + "A\tquant\t8000\t1.4\tNA\ta\ta.ld\nB\tcc\t6000\tNA\t0.25\tb\tb.ld\n"
                + "C\tquant\t7000\t1\tNA\tc\tc.ld\nD\tquant\t7000\t1\tNA\td\td.ld\n");
        trait("a",A,ZA);
        trait("b",B,ZB);
        trait("c",List.of("v","y","z"),0,7.6,0);
        trait("d",List.of("t","v","z"),7.6,0,0);
    }

    private void trait(String name,List<String> ids,double... z) throws IOException {
        var stats = new StringBuilder("SNP\tbeta\tvarbeta\n");
        var ld = new StringBuilder("SNP\t"+String.join("\t",ids)+"\n");
        for (int i=0;i<ids.size();i++) {
            // Non-unit, SNP-specific standard errors force beta/sqrt(varbeta) conversion.
            double se = i%2==0 ? .125 : .25;
            stats.append(ids.get(i)).append('\t').append(z[i]*se).append('\t').append(se*se).append('\n');
            ld.append(ids.get(i));
            for (int j=0;j<ids.size();j++) ld.append(i==j ? "\t1" : "\t0");
            ld.append('\n');
        }
        Files.writeString(dir.resolve(name),stats);
        Files.writeString(dir.resolve(name+".ld"),ld);
    }

    private Path run(int code,String plan,String... flags) throws IOException {
        Files.writeString(dir.resolve("pairs"),"comparison\tgroup\ttrait1\ttrait2\n"+plan);
        var out = dir.resolve("results");
        var args = new ArrayList<>(List.of("--engine","native","--method","susie",
                "--traits",dir.resolve("traits").toString(),"--pairs",dir.resolve("pairs").toString(),
                "--out",out.toString()));
        args.addAll(List.of(flags));
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log)) {
            assertEquals(code,ColocSignalsCli.run(args.toArray(String[]::new),stream,stream),log.toString());
        }
        assertFalse(Files.exists(out.resolve("R.log")));
        return out;
    }

    private static List<Map<String,String>> rows(Path out,String name) throws IOException {
        var lines = Files.readAllLines(out.resolve(name+".tsv"));
        String[] headers = lines.get(0).split("\t",-1);
        var result = new ArrayList<Map<String,String>>();
        for (String line:lines.subList(1,lines.size())) {
            String[] fields = line.split("\t",-1);
            assertEquals(headers.length,fields.length,line);
            var row = new HashMap<String,String>();
            for (int i=0;i<headers.length;i++) assertNull(row.put(headers[i],fields[i]));
            result.add(row);
        }
        return result;
    }

    private static SusieRssSolver.Fit direct(List<String> ids,double[] z,int n) {
        double[][] ld = new double[z.length][z.length];
        for (int i=0;i<z.length;i++) ld[i][i]=1;
        return SusieRssSolver.solve(new SusieRssInput(ids,z.clone(),ld,new boolean[z.length]),
                new SusieRssSolver.Settings(n,5,.2,true,.001,100,.95,.5),new ArrayList<>());
    }

    @Test void fullLocusBayesFactorsMatchExplicitConfigurationsAndTrimKeepsEffectIds() throws IOException {
        Path out = run(0,AB+AC);
        var runtime = rows(out,"runtime").get(0);
        assertEquals("native",runtime.get("engine"));
        assertEquals("susie",runtime.get("method"));
        assertEquals("0.14.2",runtime.get("susieR_reference"));
        assertEquals("6.0.3",runtime.get("coloc_reference"));
        assertFalse(runtime.get("java").isBlank());
        var options = rows(out,"options").get(0);
        assertEquals("5",options.get("effects"));
        assertEquals("100",options.get("iterations"));
        assertEquals(.5,Double.parseDouble(options.get("overlap")));
        assertEquals(.5,Double.parseDouble(options.get("purity")));
        assertEquals(5e-6,Double.parseDouble(options.get("p12")));

        var sets = rows(out,"susie-sets");
        assertEquals(5,sets.size()); // A occurs in two jobs, its two singleton sets appear only once.
        assertEquals(Set.of("A1x","A2y","B1x","B2t","C1y"),new HashSet<>(sets.stream()
                .map(r->r.get("trait")+r.get("signal")+r.get("SNP")).toList()));
        var signals = rows(out,"signals");
        assertEquals(Set.of("AB11","AB12","AB21","AB22","AC21"),new HashSet<>(signals.stream()
                .map(r->r.get("comparison")+r.get("signal1")+r.get("signal2")).toList()));
        assertEquals(5,signals.size());
        var snps = rows(out,"snps");
        assertEquals(4*6+3,snps.size());
        var a = direct(A,ZA,8000);
        var b = direct(B,ZB,6000);
        for (var r:signals) {
            if (!r.get("comparison").equals("AB")) continue;
            double[] x = a.effects()[Integer.parseInt(r.get("signal1"))-1].lbf;
            double[] y = b.effects()[Integer.parseInt(r.get("signal2"))-1].lbf;
            // Enumerate ordered distinct and shared causes without the coloc implementation.
            double[] h = {1,0,0,0,0};
            var shared = new HashMap<String,Double>();
            for (int i=0;i<x.length;i++) {
                h[1]+=1e-4*Math.exp(x[i]);
                h[2]+=1e-4*Math.exp(y[i]);
                for (int j=0;j<y.length;j++) {
                    double product = Math.exp(x[i]+y[j]);
                    if (A.get(i).equals(B.get(j))) {
                        h[4]+=5e-6*product;
                        shared.put(A.get(i),5e-6*product);
                    } else h[3]+=1e-8*product;
                }
            }
            double total = Arrays.stream(h).sum();
            for (int k=0;k<5;k++)
                assertEquals(h[k]/total,Double.parseDouble(r.get("h"+k)),1e-12);
            for (var s:snps) {
                if (s.get("comparison").equals("AB") && s.get("signal1").equals(r.get("signal1"))
                        && s.get("signal2").equals(r.get("signal2")))
                    assertEquals(shared.remove(s.get("SNP"))/h[4],Double.parseDouble(s.get("posterior")),1e-12);
            }
            assertTrue(shared.isEmpty());
        }
        var top = rows(out,"maxima");
        assertEquals(List.of("AB11","AC21"),top.stream()
                .map(r->r.get("comparison")+r.get("signal1")+r.get("signal2")).toList());
        for (var r:top) assertEquals("PASS",r.get("decision"));
    }

    @Test void signedLdAndPurityRankingDoNotRenumberComponents() throws IOException {
        trait("a",List.of("x","y","z"),8,-8,6.5);
        Files.writeString(dir.resolve("a.ld"),"SNP\tx\ty\tz\nx\t1\t-0.98\t0\ny\t-0.98\t1\t0\nz\t0\t0\t1\n");
        var out = run(0,AB,"--effects","2","--purity","0.9","--overlap","0");
        var sets = rows(out,"susie-sets").stream().filter(r->r.get("trait").equals("A")).toList();
        assertEquals(3,sets.size());
        for (var r:sets) {
            boolean singleton = r.get("SNP").equals("z");
            assertEquals(singleton?"2":"1",r.get("signal"));
            assertEquals(singleton?1:.98,Double.parseDouble(r.get("purity")),1e-12);
            assertTrue(Double.parseDouble(r.get("coverage"))>=.95);
        }
        assertEquals(4,rows(out,"signals").size());
    }

    @Test void noOverlappingSignalWithholdsOnlyIncompleteGroupMaximum() throws IOException {
        Path out = run(0,AB+AD+AC);
        assertEquals(List.of("OK","NO_RESULT","OK"),rows(out,"comparisons").stream()
                .map(r->r.get("status")).toList());
        assertEquals(List.of("AC"),rows(out,"maxima").stream().map(r->r.get("comparison")).toList());
        assertEquals(5,rows(out,"signals").size());
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("Group maxima withheld"));
    }

    @Test void noCredibleSetsDoesNotMeanEvidenceForH0() throws IOException {
        trait("c",List.of("x","y","z"),0,0,0);
        Path out = run(0,AC);
        assertNoPosterior(out,"NO_RESULT");
    }

    @ParameterizedTest @ValueSource(booleans={true,false})
    void missingOrIndefiniteLdLeavesOtherGroupsAvailable(boolean missing) throws IOException {
        if (missing) Files.delete(dir.resolve("d.ld"));
        else Files.writeString(dir.resolve("d.ld"),"SNP\tt\tv\tz\nt\t1\t.9\t.9\nv\t.9\t1\t-.9\nz\t.9\t-.9\t1\n");
        var out = run(missing?3:2,AB+AD+AC);
        assertEquals(List.of("OK",missing?"SKIP3":"FAIL2","OK"),
                rows(out,"comparisons").stream().map(r->r.get("status")).toList());
        assertEquals(List.of("AC"),rows(out,"maxima").stream().map(r->r.get("comparison")).toList());
        assertEquals(5,rows(out,"signals").size());
    }

    @ParameterizedTest @ValueSource(strings={
            "SNP\ty\tv\tz\nv\t1\t0\t0\ny\t0\t1\t0\nz\t0\t0\t1\n",
            "SNP\tv\ty\tz\ny\t1\t0\t0\nv\t0\t1\t0\nz\t0\t0\t1\n",
            "SNP\tv\ty\tz\nv\t1\t.2\t0\ny\t0\t1\t0\nz\t0\t0\t1\n",
            "SNP\tv\ty\tz\nv\t1\t0\t0\ny\t0\t.9\t0\nz\t0\t0\t1\n",
            "SNP\tv\ty\tz\nv\t1\t0\t0\ny\t0\t1\t0\nz\t0\t0\t1\nz\t0\t0\t1\n"})
    void refusesMalformedLd(String ld) throws IOException {
        Files.writeString(dir.resolve("c.ld"),ld);
        assertNoPosterior(run(2,AC),"FAIL2");
    }

    @Test void marginalPriorUsesWholeTraitBeforeIntersection() throws IOException {
        // Six variants in A, three shared. The marginal mass exceeds one only before intersection.
        assertNoPosterior(run(2,AC,"--p1","0.17"),"FAIL2");
    }

    @Test void refusesFewerThanTwoSharedVariants() throws IOException {
        trait("c",List.of("y","other"),7.6,0);
        assertNoPosterior(run(2,AC),"FAIL2");
    }

    @Test void exclusivePerVariantPriorsRequireAllThreeTerms() throws IOException {
        assertFalse(Files.exists(run(2,AB,"--prior-mode","exclusive","--p12",".0019").resolve("signals.tsv")));
    }

    @Test void explicitExclusivePriorsCanHaveLargerSharedThanSingleTraitProbability() throws IOException {
        var out = run(0,AB,"--prior-mode","exclusive","--p1",".0007","--p2",".0103","--p12",".0019");
        assertEquals("exclusive",rows(out,"options").get(0).get("prior_mode"));
        assertEquals(4,rows(out,"signals").size());
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("Exclusive per-SNP priors"));
    }

    @Test void refusesBadRule() throws IOException {
        assertFalse(Files.exists(run(2,AB,"--h4-rule","gte").resolve("signals.tsv")));
    }

    @Test void refusesUnconvergedFits() throws IOException {
        assertNoPosterior(run(2,AB,"--iterations","1"),"FAIL2");
    }

    private static void assertNoPosterior(Path out,String status) throws IOException {
        assertEquals(status,rows(out,"comparisons").get(0).get("status"));
        for (String name:List.of("signals","maxima","snps")) assertTrue(rows(out,name).isEmpty());
    }

    @ParameterizedTest @ValueSource(strings={"--rscript","--timeout"})
    void nativeEngineRejectsRSettings(String flag) throws IOException {
        assertFalse(Files.exists(run(2,AB,flag,"30").resolve("signals.tsv")));
    }
}
