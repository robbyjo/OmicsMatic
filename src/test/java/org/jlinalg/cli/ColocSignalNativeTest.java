/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import org.jlinalg.coloc.ColocAbf;
import org.jlinalg.coloc.ColocAbfInput;
import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;

import static org.jlinalg.coloc.ColocAbfInput.TraitType.*;
import static org.junit.jupiter.api.Assertions.*;

final class ColocSignalNativeTest {
    @TempDir Path dir;
    private static final String BETA = "SNP\tbeta\tvarbeta\n";
    private static final String P = "SNP\tpvalues\tMAF\n";
    private static final String AB = "AB\tgene\tA\tB\n";
    private static final String PLAN = "comparison\tgroup\ttrait1\ttrait2\n";

    @BeforeEach void inputs() throws IOException {
        Files.writeString(dir.resolve("traits"), "trait\ttype\tn\tsdY\ts\tstats\tld\n"
                + "A\tquant\t800\t1.4\tNA\ta\tNA\nB\tcc\t2000\tNA\t0.25\tb\tNA\n"
                + "C\tquant\t900\t1\tNA\tc.gz\tNA\nD\tcc\t5000\tNA\t0.1\td\tNA\n");
        Files.writeString(dir.resolve("a"), BETA+"x\t0.1\t0.04\ny\t-0.7\t0.01\nz\t0\t0.04\n");
        Files.writeString(dir.resolve("b"), P+"y\t1e-9\t0.2\nx\t1\t0.5\n");
        try (var gz = new GZIPOutputStream(Files.newOutputStream(dir.resolve("c.gz")))) {
            gz.write((P+"x\t1e-8\t0.3\ny\t0.9\t0.4\n").getBytes(StandardCharsets.UTF_8));
        }
        Files.writeString(dir.resolve("d"), BETA+"x\t0.6\t0.01\ny\t0\t0.01\n");
    }

    private Path run(int expected, String pairs, String... flags) throws IOException {
        Path out = dir.resolve("results");
        Files.writeString(dir.resolve("pairs"), PLAN+pairs);
        var args = new ArrayList<>(List.of("--engine","native","--method","abf",
                "--traits",dir.resolve("traits").toString(),"--pairs",dir.resolve("pairs").toString(),
                "--out",out.toString()));
        args.addAll(List.of(flags));
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log)) {
            assertEquals(expected, ColocSignalsCli.run(args.toArray(String[]::new),stream,stream),log.toString());
        }
        return out;
    }

    private static List<Map<String,String>> rows(Path out, String name) throws IOException {
        var lines = Files.readAllLines(out.resolve(name+".tsv"));
        String[] headers = lines.get(0).split("\t",-1);
        var result = new ArrayList<Map<String,String>>();
        for (var line : lines.subList(1,lines.size())) {
            String[] values = line.split("\t",-1);
            assertEquals(headers.length,values.length,line);
            var row = new HashMap<String,String>();
            for (int i=0;i<values.length;i++) assertNull(row.put(headers[i],values[i]));
            result.add(row);
        }
        return result;
    }

    @Test void mixedBatchMatchesSingleAnalysisAndRanksByConditionalPosterior() throws IOException {
        Path out = run(0,AB+"AC\tgene\tA\tC\nBC\tprotein\tB\tC\nAD\tthird\tA\tD\n");
        assertEquals("native",rows(out,"runtime").get(0).get("engine"));
        assertFalse(Files.exists(out.resolve("R.log")));
        assertFalse(Files.exists(out.resolve("susie-sets.tsv")));
        var signals = rows(out,"signals");
        assertEquals(4,signals.size());
        var first = signals.get(0);
        assertEquals("AB",first.get("comparison"));
        assertEquals("0",first.get("signal1"));
        assertEquals("0",first.get("signal2"));
        assertEquals("2",first.get("nsnps"));
        var a = new ColocAbfInput(QUANTITATIVE,List.of("x","y","z"),new double[]{.1,-.7,0},
                new double[]{.04,.01,.04},null,null,800.,1.4,null,null);
        var b = new ColocAbfInput(CASE_CONTROL,List.of("y","x"),null,null,new double[]{1e-9,1},
                new double[]{.2,.5},2000.,null,.25,null);
        var reference = ColocAbf.analyze(a,b);
        for (int i=0;i<=4;i++)
            assertEquals(reference.hypothesisPosteriors()[i],Double.parseDouble(first.get("h"+i)),1e-12);
        assertEquals(List.of("AB","BC","AD"),rows(out,"maxima").stream().map(r->r.get("comparison")).toList());
        var ranked = rows(out,"snps");
        assertEquals(8,ranked.size());
        assertEquals("y",ranked.get(0).get("SNP"));
        assertEquals("1",ranked.get(0).get("rank"));
        assertEquals(reference.variants().get(1).sourceConditionalSharedPosterior(),
                Double.parseDouble(ranked.get(0).get("posterior")),1e-12);
        assertEquals(1,Double.parseDouble(ranked.get(1).get("cumulative")),1e-12);
    }

    @Test void boundaryTiesAreRetained() throws IOException {
        Files.writeString(dir.resolve("a"), BETA+"x\t0\t0.1\ny\t0\t0.1\n");
        Files.writeString(dir.resolve("b"), P+"x\t1\t0.5\ny\t1\t0.5\n");
        var out = run(0,AB,"--coverage","0.4","--h4","0");
        var scores = rows(out,"snps");
        assertEquals(2,scores.size());
        for (var r : scores) {
            assertEquals(.5,Double.parseDouble(r.get("posterior")),1e-14);
            assertEquals("true",r.get("in_set"));
        }
    }

    @ParameterizedTest @ValueSource(booleans={true,false})
    void affectedGroupLosesOnlyItsMaximum(boolean missing) throws IOException {
        if (missing) Files.delete(dir.resolve("d"));
        else Files.writeString(dir.resolve("d"), BETA+"x\t0\t0\nz\t0\t1\n");
        Path out = run(missing?3:2,AB+"AD\tgene\tA\tD\nBC\tprotein\tB\tC\n");
        assertEquals(List.of("OK",missing?"SKIP3":"FAIL2","OK"),
                rows(out,"comparisons").stream().map(r->r.get("status")).toList());
        assertEquals(2,rows(out,"signals").size());
        assertEquals(List.of("BC"),rows(out,"maxima").stream().map(r->r.get("comparison")).toList());
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("Group maxima withheld"));
    }

    @ParameterizedTest @ValueSource(strings={
        P+"x\t0.1\t0.2\nx\t0.1\t0.3\ny\t0.3\t0.3\n",
        P+"x\t0.1\t0.2\nother\t0.2\t0.3\n",
        P+"x\t0.1\t0.51\ny\t0.2\t0.3\n",
        P+"x\t0\t0.2\ny\t0.2\t0.3\n",
        P+"x\t0.1\t0.2\ny\t0.2\t0.3\nNA\t1\t0.3\n",
        BETA+"x\t1e308\t1e-308\ny\t0\t1\n",
        BETA+"x\tNaN\t1\ny\t0\t1\n"
    })
    void invalidRegionFailsWithoutPosteriorRows(String data) throws IOException {
        Files.writeString(dir.resolve("b"),data);
        Path out = run(2,AB);
        assertEquals("FAIL2",rows(out,"comparisons").get(0).get("status"));
        for (var name : List.of("signals","maxima","snps")) assertTrue(rows(out,name).isEmpty());
    }

    @Test void marginalPriorIsCheckedBeforeIntersectingIds() throws IOException {
        // A has three variants, but A and B share only two.
        var out = run(2,AB,"--p1","0.34");
        assertEquals("FAIL2",rows(out,"comparisons").get(0).get("status"));
        assertTrue(rows(out,"signals").isEmpty());
    }

    @ParameterizedTest @ValueSource(strings={"--rscript","--timeout"})
    void rejectsRProcessSettings(String flag) throws IOException {
        assertFalse(Files.exists(run(2,AB,flag,"30").resolve("signals.tsv")));
    }

    @Test void inclusiveH4IsExplicitAndPreservesTheOddsCheck() {
        var pair = new ColocSignalRanking.Pair("gene","AB",1,2,0,0,0,.2,.8);
        assertEquals("FAIL",ColocSignalRanking.decide(pair,.8,0).pass());
        assertEquals("PASS",ColocSignalRanking.decide(pair,.8,0,true).pass());
        assertEquals("FAIL",ColocSignalRanking.decide(pair,.8,4,true).pass());
    }

    @Test void nativeSusieReportsMissingManifests() {
        var output = new PrintStream(OutputStream.nullOutputStream());
        int code = ColocSignalsCli.run(new String[]{"--engine","native","--method","susie",
                "--traits",dir.resolve("missing").toString(),"--pairs",dir.resolve("missing").toString(),
                "--out",dir.resolve("new").toString()},output,output);
        assertEquals(3,code);
    }
}
