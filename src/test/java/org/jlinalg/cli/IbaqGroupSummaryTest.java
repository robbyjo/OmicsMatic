/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import static java.nio.charset.StandardCharsets.UTF_8;
import static org.junit.jupiter.api.Assertions.*;

class IbaqGroupSummaryTest {
    @TempDir Path dir;
    private static final String HEADER = "Protein IDs\ta\tb\tc\td\te\n";
    private static final String DESIGN = "sample\tgroup\nd\tZ\na\tA\nb\tA\ne\tZ\nc\tA\n";
    private static final List<String> COLUMNS = List.of("protein_id","group","replicates",
            "observed","imputed","unresolved","raw_mean","raw_sd","log2_mean","log2_sd",
            "filled_log2_mean","filled_log2_sd");

    private Path run(String mode, String input, String design, int expected, String... options) throws IOException {
        Path work = Files.createTempDirectory(dir,"case");
        Path data = Files.writeString(work.resolve("values.tsv"),input);
        Path map = Files.writeString(work.resolve("design.tsv"),design);
        Path out = work.resolve("result");
        var args = new ArrayList<>(List.of(mode,"--input",data.toString(),"--design",map.toString(),
                "--out",out.toString()));
        args.addAll(List.of(options));
        var log = new ByteArrayOutputStream();
        try (var console = new PrintStream(log,true,UTF_8)) {
            int code = ProteinGroupsCli.run(args.toArray(String[]::new),console,console);
            assertEquals(expected,code,log.toString(UTF_8));
        }
        return out;
    }

    private static List<Map<String,String>> summaries(Path out) throws IOException {
        try (var table = AnalysisFileSupport.open(out.resolve("group-summary.tsv"),COLUMNS.toArray(String[]::new))) {
            assertEquals(COLUMNS,table.getHeaderNames());
            return table.getRecords().stream().map(row -> row.toMap()).toList();
        }
    }

    private static void counts(Map<String,String> row, int observed, int imputed, int unresolved) {
        assertEquals(observed+imputed+unresolved,Integer.parseInt(row.get("replicates")));
        assertEquals(observed,Integer.parseInt(row.get("observed")));
        assertEquals(imputed,Integer.parseInt(row.get("imputed")));
        assertEquals(unresolved,Integer.parseInt(row.get("unresolved")));
    }

    private static void check(Map<String,String> row, String field, double expected) {
        assertEquals(expected,Double.parseDouble(row.get(field)),1e-12,field);
    }

    @Test void retainedRowsUseSourceOrderAndInterleavedDesignOrder() throws IOException {
        String data = HEADER + "Y;X\t1\t4\t0\t8\t16\n"
                + "drop\t1\t0\t0.125\t8\tNA\n"
                + "B\t4\t4\t2\t1\t1\n";
        var rows = summaries(run("ibaq",data,DESIGN,0));
        assertEquals(List.of("Y;X/Z","Y;X/A","B/Z","B/A"),
                rows.stream().map(r -> r.get("protein_id")+"/"+r.get("group")).toList());
        counts(rows.get(0),2,0,0);
        check(rows.get(0),"raw_mean",12);
        check(rows.get(0),"raw_sd",Math.sqrt(32));
        var a = rows.get(1);
        counts(a,2,1,0);
        check(a,"raw_mean",2.5);
        check(a,"raw_sd",3/Math.sqrt(2));
        check(a,"log2_mean",1);
        check(a,"log2_sd",Math.sqrt(2));
        // The only retained donor for c is 2. The filled log2 triplicate is [0,2,1].
        check(a,"filled_log2_mean",1);
        check(a,"filled_log2_sd",1);
        check(rows.get(2),"raw_sd",0);
        check(rows.get(2),"filled_log2_sd",0);
    }

    @Test void referenceTestsLeaveSummariesUnchangedAndUseTheSameFills() throws IOException {
        String data = HEADER + "Y\t1\t4\tNA\t8\t16\nB\t1\t2\t1\t4\t8\nC\t2\t4\t4\t2\t4\n";
        Path tested = run("ibaq",data,DESIGN,0,"--reference","Z");
        var rows = summaries(tested);
        assertEquals(summaries(run("ibaq",data,DESIGN,0)),rows);
        // Type 7 interpolation between log2(1) and log2(4) gives 0.02.
        double filled = 2.02/3;
        check(rows.get(1),"filled_log2_mean",filled);
        try (var table = AnalysisFileSupport.open(tested.resolve("contrasts.tsv"),"protein_id","group")) {
            var row = table.getRecords().get(0).toMap();
            assertEquals("Y",row.get("protein_id"));
            assertEquals("A",row.get("group"));
            check(row,"filled_pooled_difference",filled-3.5);
            check(row,"observed_welch_difference",1-3.5);
        }
    }

    @Test void missingSampleLeavesOnlyTheAffectedFilledSummaryUndefined() throws IOException {
        Path out = run("ibaq",HEADER+"P\t1\t4\t\t8\t16\n",DESIGN,0);
        var rows = summaries(out);
        counts(rows.get(0),2,0,0);
        check(rows.get(0),"filled_log2_mean",3.5);
        var a = rows.get(1);
        counts(a,2,0,1);
        check(a,"raw_mean",2.5);
        check(a,"log2_sd",Math.sqrt(2));
        assertEquals("NA",a.get("filled_log2_mean"));
        assertEquals("NA",a.get("filled_log2_sd"));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("No observed values for c"));
    }

    @Test void singletonHasAMeanAndNoSampleDeviation() throws IOException {
        var row = summaries(run("ibaq","Protein IDs\ta\nP\t0.25\n","sample\tgroup\na\tA\n",0)).get(0);
        counts(row,1,0,0);
        check(row,"raw_mean",0.25);
        check(row,"log2_mean",-2);
        check(row,"filled_log2_mean",-2);
        for (String field : List.of("raw_sd","log2_sd","filled_log2_sd")) assertEquals("NA",row.get(field));
    }

    @Test void rawSpreadSurvivesNearlyTiedLargeValues() throws IOException {
        var rows = summaries(run("ibaq",HEADER+"P\t1\t2\t4\t10000000000000000\t10000000000000002\n",DESIGN,0));
        // Adjacent doubles can have equal log2 values. Compute the raw spread on the original input.
        check(rows.get(0),"raw_sd",Math.sqrt(2));
    }

    @Test void emptyRetentionWritesOnlyTheHeader() throws IOException {
        Path out = run("ibaq",HEADER+"P\t1\t0\t0\t8\t16\n",DESIGN,0);
        assertTrue(summaries(out).isEmpty());
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("NO PROTEINS RETAINED"));
    }

    @Test void missingSampleWithReferencePublishesNoPartialSummary() throws IOException {
        Path out = run("ibaq",HEADER+"P\t1\t4\t0\t8\t16\n",DESIGN,2,"--reference","Z");
        assertFalse(Files.exists(out.resolve("group-summary.tsv")));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("FAIL2"));
    }

    @Test void tmtDoesNotEmitIbaqStatistics() throws IOException {
        String data = "Protein IDs\tReverse\tPotential contaminant\tOnly identified by site\tUnique peptides\t"
                + "a\tb\tc\td\te\nP\t\t\t\t1\t1\t2\t4\t8\t16\n";
        Path out = run("tmt",data,DESIGN,0);
        assertTrue(Files.exists(out.resolve("matrix.tsv")));
        assertFalse(Files.exists(out.resolve("group-summary.tsv")));
    }

    @Test void inputLedgerKeepsZerosDistinctFromBlanksAndCountsExcludedRows() throws IOException {
        Path out = run("ibaq",HEADER+"K\t0\t0\t6\tNA\t\nN\t0\t0\t0\t1\t2\n",DESIGN,0);
        try (var table = AnalysisFileSupport.open(out.resolve("group-input.tsv"),"protein_id","group")) {
            var rows = table.getRecords().stream().map(r -> r.toMap()).toList();
            assertEquals(4,rows.size());
            assertEquals("Z",rows.get(0).get("group"));
            assertEquals("2",rows.get(0).get("absent"));
            assertEquals("NA",rows.get(0).get("recorded_mean"));
            var k = rows.get(1);
            assertEquals("0",k.get("eligible"));
            assertEquals("2",k.get("zero"));
            assertEquals("1",k.get("positive"));
            check(k,"recorded_mean",2);
            check(k,"recorded_sd",Math.sqrt(12));
            check(k,"positive_mean",6);
            assertEquals("NA",k.get("positive_sd"));
            assertEquals("0",rows.get(2).get("eligible"));
            check(rows.get(3),"recorded_sd",0);
            assertEquals("NA",rows.get(3).get("positive_mean"));
        }
    }
}
