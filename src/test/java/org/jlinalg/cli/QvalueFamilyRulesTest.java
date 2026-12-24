/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.apache.commons.csv.CSVRecord;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static java.nio.charset.StandardCharsets.UTF_8;
import static org.junit.jupiter.api.Assertions.*;

final class QvalueFamilyRulesTest {
    @TempDir Path root;

    private Path check(int expected, String rows, String... flags) throws IOException {
        Path dir = Files.createTempDirectory(root,"family-");
        Path input = dir.resolve("in.tsv"), out = dir.resolve("result");
        Files.writeString(input,"family\tp\n" + rows.replace(' ','\t'));
        var args = new ArrayList<>(List.of("grouped","--input",input.toString(),"--group-columns","family",
                "--out",out.toString()));
        Collections.addAll(args,flags);
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log,true,UTF_8)) {
            assertEquals(expected, QvalueCli.run(args.toArray(String[]::new),stream,stream), log::toString);
        }
        if (expected != 0) assertFalse(Files.exists(out.resolve("rows.tsv")));
        return out;
    }

    private static List<CSVRecord> read(Path out, String file) throws IOException {
        try (var t = PhmTables.open(out.resolve(file+".tsv"))) { return t.getRecords(); }
    }

    @Test void contiguousAndInterleavedModesAgreeAndCheckTheLastBlock() throws IOException {
        String rows = "a .025\na .7\nb .5\nb NA\nb .03\n";
        var a = check(0,rows,"--pi0","1","--lfdr-out","false","--fdr-level",".05");
        var b = check(0,rows,"--pi0","1","--lfdr-out","false","--fdr-level",".05","--contiguous","true");
        for (String f : List.of("families.tsv","rows.tsv","lambda.tsv"))
            assertEquals(-1,Files.mismatch(a.resolve(f),b.resolve(f)));
        var family = read(b,"families").get(0);
        assertEquals("a",family.get("group.family"));
        assertEquals("1",family.get("discoveries"));
        assertEquals("0.025",family.get("largest_passing_p"));
        check(2,rows+"a .08\n","--pi0","1","--lfdr-out","false","--contiguous","true");
        check(2,rows+"c 2\n","--pi0","1","--lfdr-out","false","--contiguous","true","--on-error","report");
    }

    @Test void strictThresholdAndNoSelectionHaveDistinctBounds() throws IOException {
        var out = check(0,"a .025\na .7\nb .02\nb .8\n","--pi0","1","--lfdr-out","false",
                "--fdr-level",".05","--comparison","lt");
        var f = read(out,"families");
        assertEquals("0",f.get(0).get("discoveries"));
        assertEquals("NA",f.get(0).get("largest_passing_p"));
        assertEquals("0.02",f.get(1).get("largest_passing_p"));
    }

    @Test void r002FallbackIsNeverAValidPiZeroEstimate() throws IOException {
        String rows = "a .01\nb .99\nb 1\n";
        var out = check(0,rows,"--mode","pi0","--pi0-method","bootstrap","--on-error","r002");
        var f = read(out,"families");
        assertEquals("FALLBACK_PI1_ONE",f.get(0).get("status"));
        assertEquals("1.0",f.get(0).get("pi1"));
        assertEquals("NA",f.get(0).get("pi0"));
        assertEquals("OK",f.get(1).get("status"));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("fallback"));
        check(2,rows,"--mode","pi0","--on-error","r002");
        check(2,rows,"--mode","pi0","--pi0-method","bootstrap","--on-error","r002","--lambda","1");
    }

    @Test void reportDistinguishesDroppedMissingAndUnestimable() throws IOException {
        var out = check(0,"a 1\na NA\nb NA\nb .01\nc 1\nd .\nd NA\n","--mode","pi0","--min-rows","2",
                "--on-error","report","--lambda",".5");
        var f = read(out,"families");
        assertEquals(List.of("OK","FAILED","BELOW_MIN_ROWS","FAILED"),f.stream().map(r->r.get("status")).toList());
        assertEquals("2.0",f.get(0).get("mean_pi0_lambda"));
        assertEquals("1.0",f.get(0).get("pi0"));
        assertEquals("NA",f.get(1).get("pi1"));
        assertEquals("0",f.get(3).get("n"));
        assertEquals(7,read(out,"rows").size());
        assertEquals(1,read(out,"lambda").size());
    }

    @Test void r043ZeroReplacementIsOptInAndAudited() throws IOException {
        var out = check(0,"A 0\nA .95\n","--pi0","1","--lfdr-out","false","--replace-zero","true");
        var row = read(out,"rows").get(0);
        assertEquals("0.0",row.get("p"));
        assertEquals(2*Double.MIN_NORMAL,Double.parseDouble(row.get("qvalue")));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("MIN_NORMAL"));
    }

    @Test void malformedOptionsCannotTurnIntoReportableEstimationFailures() throws IOException {
        for (String[] flags : List.of(new String[]{"--eps","1"},new String[]{"--lambda",".9,.8"},
                new String[]{"--transf","none"},new String[]{"--min-rows","0"},new String[]{"--comparison","lt"},
                new String[]{"--pi0-method","other"},new String[]{"--lambda",".2,.4,.4,.5"}))
            check(2,"a .1\n","--on-error","report",flags[0],flags[1]);
        check(2,"a .1\n","--on-error","report","--pi0",".5","--lambda",".5");
        check(2,"a .1\n","--on-error","report","--mode","pi0","--adj","2");
        check(2,"a .1\nb\n","--on-error","report");
        check(2,"","--on-error","report");
    }

    @Test void scalarLambdaUsesTheStockMeanBeforeDivisionAtTheFivePercentBoundary() throws IOException {
        String data = "A .007500000000000001\nA .2\nA .3\nA .4\nA .5\nA .6\nA .7\nA .75\nA .8\nA .9\n";
        var out = check(0,data,"--lambda",".85","--lfdr-out","false","--comparison","lt","--fdr-level",".05");
        var row = read(out,"rows").get(0);
        assertEquals(.05,Double.parseDouble(row.get("qvalue")));
        assertEquals("FALSE",row.get("significant"));
        assertEquals((1.0 / 10) / (1-.85),Double.parseDouble(read(out,"families").get(0).get("pi0")));
    }
}
