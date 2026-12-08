/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class MetileneStatsTest {
    @TempDir Path dir;
    static MetileneTests.Site site(int pos, double[] a, double[] b) {
        return new MetileneTests.Site(pos, new double[][]{a,b});
    }
    @Test void smallSamplesUseStrictExactTailAndAverageTies() {
        var separated = MetileneTests.calculate(List.of(site(10,new double[]{0,0,0},new double[]{1,1,1})),false);
        assertEquals(.1,separated.mw(),1e-14);
        var ties = MetileneTests.calculate(List.of(site(10,new double[]{0,0,1},new double[]{0,1,1})),false);
        // U=3, P(U < 3)=(1+1+2)/20. Both tails are counted.
        assertEquals(.4,ties.mw(),1e-14);
        assertTrue(Double.isNaN(ties.ks()));
    }

    @Test void reportsAndAvoidsHistoricalLargeSampleVarianceOverflow() {
        assertTrue(MetileneTests.largeVariance(2000,2000));
        assertFalse(MetileneTests.largeVariance(100,100));
        double[] a = new double[2000], b = new double[2000];
        Arrays.fill(a,960,2000,1);
        Arrays.fill(b,995,2000,1);
        // The 2,035,000 A wins include half-ties. The variance product exceeds 2^32.
        double p = MetileneTests.calculate(List.of(site(1,a,b)),false).mw();
        assertTrue(p > .33 && p < .35, "overflow-free normal approximation " + p);
    }

    @Test void quadrantSweepAgreesWithExhaustiveBorderAssignments() {
        Random rnd = new Random(552);
        for (int repeat=0; repeat<15; repeat++) {
            List<MetileneTests.Site> sites = new ArrayList<>();
            for (int pos : List.of(5,7,13,35,47)) {
                double[] a = {rnd.nextInt(4)/3.0,rnd.nextInt(4)/3.0};
                double[] b = {rnd.nextInt(4)/3.0,rnd.nextInt(4)/3.0,rnd.nextInt(4)/3.0};
                sites.add(site(pos,a,b));
            }
            assertEquals(bruteKs(sites),MetileneTests.calculate(sites,true).ks(),1e-12);
        }
    }

    private static double bruteKs(List<MetileneTests.Site> sites) {
        List<double[]> points = new ArrayList<>();
        int[] n = new int[2];
        double[] sx = new double[2], sy = new double[2], xx = new double[2], yy = new double[2], xy = new double[2];
        for (var s : sites) for (int g=0; g<2; g++) for (double v : s.values()[g]) {
            points.add(new double[]{s.pos(),v,g});
            n[g]++;
            sx[g]+=s.pos(); sy[g]+=v; xx[g]+=(double)s.pos()*s.pos(); yy[g]+=v*v; xy[g]+=s.pos()*v;
        }
        double[] maxima = new double[2];
        for (double[] anchor : points) for (int dx : new int[]{-1,1}) for (int dy : new int[]{-1,1}) {
            for (int mask=0; mask<8; mask++) {
                int[] counts = new int[2];
                for (double[] p : points) {
                    double x = (p[0]-anchor[0])*dx, y = (p[1]-anchor[1])*dy;
                    if (x<0 || y<0) continue;
                    boolean include = x>0 && y>0 || x==0 && y>0 && (mask&1)!=0
                        || y==0 && x>0 && (mask&2)!=0 || x==0 && y==0 && (mask&4)!=0;
                    if (include) counts[(int)p[2]]++;
                }
                int g = (int)anchor[2];
                maxima[g] = Math.max(maxima[g],Math.abs((double)counts[0]/n[0]-(double)counts[1]/n[1]));
            }
        }
        double corr2=0;
        for (int g=0;g<2;g++) corr2+=Math.pow(xy[g]-sx[g]*sy[g]/n[g],2) /
            ((xx[g]-sx[g]*sx[g]/n[g])*(yy[g]-sy[g]*sy[g]/n[g]));
        double s = Math.sqrt((double)n[0]*n[1]/(n[0]+n[1]));
        double k = (maxima[0]+maxima[1])*s/2/(1+Math.sqrt(1-corr2/2)*(.25-.75/s));
        double prev=0, sum=0;
        for (int i=1;i<=100;i++) {
            double term = Math.exp(-2*k*k*i*i);
            sum += ((i&1)==1 ? term : -term);
            if (term<=.001*prev || term<=1e-8*sum) return 2*sum;
            prev=term;
        }
        return 1;
    }

    @Test void overlappingAndEmptyBedRowsHandleFirstAndLastMatrixPositions() throws Exception {
        Path matrix = dir.resolve("matrix.tsv"), bed = dir.resolve("regions.bed"), out = dir.resolve("out");
        Files.writeString(matrix,"chr\tpos\tA_1\tB_1\nchr1\t1\t0.1\t0.9\nchr1\t2\t0.2\t0.8\nchr1\t3\t0.4\t0.6\n");
        Files.writeString(bed,"chr1\t1\t3\nchr1\t0\t1\nchr1\t0\t3\nchr9\t0\t1\n");
        var errors = new ByteArrayOutputStream();
        int rc = MetileneStats.run("region-stats",new String[]{"--matrix",matrix.toString(),"--regions",bed.toString(),
            "--out",out.toString(),"--group-a","A","--group-b","B","--min-diff","0"},System.out,new PrintStream(errors));
        assertEquals(0,rc);
        var rows = Files.readAllLines(out.resolve("calls.tsv"));
        assertEquals(List.of("2","1","3"),rows.stream().map(r -> r.split("\t")[5]).toList());
        assertTrue(errors.toString().contains("skipped 1 BED"));
        assertTrue(Files.readString(out.resolve("summary.tsv")).contains("tests\t3"));
    }

    @Test void missingValuesGiveActionableErrorsOrExplicitCompleteCaseResults() throws Exception {
        Path matrix = dir.resolve("matrix.tsv"), out = dir.resolve("out");
        Files.writeString(matrix,"chrom\tpos\tA\tB\nchr2\t40\tNA\t1\nchr2\t50\t0.1\t0.8\n");
        String[] args = {"--matrix",matrix.toString(),"--group-a","A","--group-b","B","--out",out.toString()};
        var err = new ByteArrayOutputStream();
        assertEquals(2,MetileneStats.run("cpg-stats",args,System.out,new PrintStream(err)));
        assertTrue(err.toString().contains("--missing drop-site"));
        assertFalse(Files.exists(out.resolve("calls.tsv")));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("--missing drop-site"));
        out = dir.resolve("new-run");
        args[args.length-1] = out.toString();
        var extended = new ArrayList<>(List.of(args));
        extended.addAll(List.of("--missing","drop-site","--adjust","bh"));
        assertEquals(0,MetileneStats.run("cpg-stats",extended.toArray(String[]::new),System.out,new PrintStream(err)));
        var row = Files.readString(out.resolve("calls.tsv")).strip().split("\t");
        assertEquals(".",row[7]);
        assertEquals("49",row[1]);
        assertTrue(Files.readString(out.resolve("summary.tsv")).contains("incomplete_candidate_sites\t1"));
        assertEquals(2,MetileneStats.run("cpg-stats",args,System.out,new PrintStream(err)));
    }
}
