package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class MajiqtlNativeCliTest {
    @TempDir Path dir;
    static final String H = "gene\tvariant\tjunction\tnominal_p\tstatistic\tgp_prediction\n";
    static final String D = "gene\tvariant\tjunction\ta\tb\tc\td\n";

    private int run(String name,String tests,String draws,String... args) throws IOException {
        var command = new ArrayList<>(List.of("weighted-test","--tests",
                Files.writeString(dir.resolve(name+".tests"),H+tests).toString(),"--null",
                Files.writeString(dir.resolve(name+".draws"),D+draws).toString(),"--out",dir.resolve(name).toString()));
        command.addAll(List.of(args));
        try (var sink=new PrintStream(OutputStream.nullOutputStream())) {
            return MajiqtlNativeCli.run(command.toArray(String[]::new),sink,sink);
        }
    }

    @Test void unweightedTailUsesStrictExceedanceAndFirstNominalLead() throws Exception {
        assertEquals(0,run("fit","G\tv2\tj\t.2\t-3\t.8\nG\tv1\tj\t.2\t-2\t.2\n",
                "G\tv1\tj\t0\t2\t2\t3\nG\tv2\tj\t-1\t-3\t-4\t-2\n","--lambda","0,1","--fwer",".25"));
        String[] row = Files.readAllLines(dir.resolve("fit/genes.tsv")).get(1).split("\t",-1);
        assertEquals("v2",row[5]);
        assertEquals(3.25,Double.parseDouble(row[8]),1e-14);
        assertEquals(0.75,Double.parseDouble(row[10]),0);
        assertEquals("1",row[12]);
        assertEquals("0.25",row[13]);
        assertEquals("OK",row[14]);
        assertEquals(5,Files.readAllLines(dir.resolve("fit/bounds.tsv")).size());
    }

    @Test void completeRectanglesAndConsistentDrawIdsAreRequired() throws Exception {
        assertEquals(2,run("hole","G\tv1\tj1\t0\t1\t0\nG\tv2\tj2\t0\t1\t0\n",""));
        assertEquals(2,run("unknown","G\tv\tj\t.1\t1\t0\n","G\tother\tj\t1\t2\t3\t4\n"));
        assertEquals(2,run("absent","G\tv\tj\t.1\t1\t0\n",""));
        assertEquals(2,run("duplicate","G\tv\tj\t.1\t1\t0\n","G\tv\tj\t1\t2\t3\t4\nG\tv\tj\t1\t2\t3\t4\n"));
        assertEquals(2,run("badobs","G\tv\tj\t.1\tNaN\t0\n",""));
        assertFalse(Files.exists(dir.resolve("unknown/genes.tsv")));
    }

    @Test void discreteCoverageMissingNullAndAllUnityLeadsRemainVisible() throws Exception {
        assertEquals(0,run("edges","G\tv\tj\t1\t0\t.2\nH\tv\tj\tNA\t1\t.8\n",
                "H\tv\tj\t1\tNA\t1\t1\nG\tv\tj\t1\t1\t1\t1\n"));
        var rows = Files.readAllLines(dir.resolve("edges/genes.tsv"));
        assertEquals(31,rows.size());
        assertTrue(rows.get(1).endsWith("MISSING_NULL"));
        String[] first = rows.get(16).split("\t",-1);
        assertEquals("",first[5]);
        assertEquals("1.0",first[7]);
        assertEquals("DISCRETE_VOLUME",first[14]);
        assertEquals(16,Files.readAllLines(dir.resolve("edges/bounds.tsv")).size());
        assertTrue(Files.readString(dir.resolve("edges/WARNINGS.md")).contains("target"));
    }

    @Test void weightedBoundsUsePairSpecificScalesAndMatchExactNullCounts() {
        double[][] draws = {{.3,-1,4,.55},{-3,.1,-2,.7}};
        double[] t = {-1,2.75};
        double[] gp = {.2,.9};
        double quantile = MajiqtlNativeModel.maxTQuantile(draws,.25);
        var fit = MajiqtlNativeModel.calibrate(draws,t,gp,1,.25,quantile);
        assertEquals(Math.exp(.7),fit.bounds()[0]/fit.bounds()[1],1e-13);
        int covered = 0;
        int exceed = 0;
        for (int r=0; r<4; r++) {
            double margin = Math.max(Math.abs(draws[0][r])-fit.bounds()[0],Math.abs(draws[1][r])-fit.bounds()[1]);
            if (margin <= 0) covered++;
            if (margin > fit.statistic()) exceed++;
        }
        assertEquals(covered/4.0,fit.volume(),0);
        assertEquals(exceed/4.0,fit.p(),0);
    }
}
