/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.NoSuchFileException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.zip.GZIPOutputStream;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import static org.junit.jupiter.api.Assertions.*;

class PandasBreakpointsTest {
    private static final String HEADER = "prediction_id\tchromosome_1\tchromosome_2\tposition_1\tposition_2"
            + "\tstrand_1\tstrand_2\ttype\tnum_reads\tnum_unique_reads\n";
    private static final String DELETION = "10\t8\t8\t20\t10\t+\t-\tdeletion\t44\t3\n";
    private static final String TRANSLOCATION = "2\tX\t13\t60\t300\t-\t+\ttranslocation\t8\t5\n";
    private static final String NONCANONICAL = "8\t8\tchr8\t11\t15\t+\t-\tdeletion\t1\t0\n";
    private static final String SUPPORT = "prediction_id,library,cell_id,comment\n";
    private static final String T0 = "10,COLO320DM_T0,x,one\n";

    @TempDir Path work;
    private final Map<String,String> options = new HashMap<>();
    private final Map<String,Object> manifest = new HashMap<>();
    private final List<String> warnings = new ArrayList<>();

    private void inputs(String calls, String evidence) throws IOException {
        options.put("breakpoints", Files.writeString(work.resolve("calls.tsv"), HEADER + calls).toString());
        Path source = work.resolve("support.csv.gz");
        try (var compressed = new GZIPOutputStream(Files.newOutputStream(source))) {
            compressed.write((SUPPORT + evidence).getBytes(StandardCharsets.UTF_8));
        }
        options.put("read-cells", source.toString());
    }

    private Path run() throws Exception {
        Path result = Files.createTempDirectory(work, "results-");
        PandasBreakpoints.calculate(options, result, manifest, warnings);
        return result;
    }

    @Test void sharedCallsRetainBothOrderingsAndLibrarySupportDoesNotReplaceJointReads() throws Exception {
        inputs(DELETION + NONCANONICAL + TRANSLOCATION,
                "8,COLO320DM_T0,a,seen-before-filter\n"
                + "10,COLO320DM_T0,b,seen-before-filter\n"
                + T0 + "2,COLO320DM_T0,y,one\n"
                + "10,COLO320DM_T0,x,\"two,quoted\"\n"
                + "10,COLO320DM_T0,NA,three\n"
                + "10,COLO320DM_T0,,four\n"
                + "10,COLO320DM_T0,N/A,five\n"
                + "10,COLO320DM_2month_RP2119,z,six\n"
                + "10,COLO320DM_1month_sgFANCM,q,seven\n"
                + "10,COLO320DM_2month_DMSO,r,eight\n"
                + "2,COLO320DM_T0,y,nine\n"
                + "2,COLO320DM_T0,x,ten\n");
        Path out = run();
        assertEquals(List.of("library\tprediction_id\tn_reads\tn_cells\ttype\tspan\tin_amplicon\tta_repeats\tnum_reads\tbrief_condition",
                "COLO320DM_1month_sgFANCM\t10\t1\t1\tdeletion\t10\tNA\tNA\t44\t1month_sgFANCM",
                "COLO320DM_2month_DMSO\t10\t1\t1\tdeletion\t10\tNA\tNA\t44\t2month_DMSO",
                "COLO320DM_2month_RP2119\t10\t1\t1\tdeletion\t10\tNA\tNA\t44\t2month_RP2119",
                "COLO320DM_T0\t2\t2\t2\ttranslocation\tNA\tNA\tNA\t8\tT0",
                "COLO320DM_T0\t10\t5\t1\tdeletion\t10\tNA\tNA\t44\tT0"),
                Files.readAllLines(out.resolve("support.tsv")));
        assertEquals(List.of("prediction_id\tsamples\tn_samples\tlabel",
                "10\t1month_sgFANCM,2month_DMSO,2month_RP2119,T0\t4\tT0,DMSO,sgFANCM,RP2119",
                "2\tT0\t1\tT0"), Files.readAllLines(out.resolve("predictions.tsv")));
        assertEquals(2, manifest.get("canonical_predictions"));
        assertEquals(5L, manifest.get("support_rows"));
        assertEquals(Map.of(1, 1L, 4, 1L), manifest.get("predictions_by_condition_count"));
        assertEquals(Map.of("global_duplicate_comments", 2L, "input_read_rows", 13L,
                "distinct_comments", 11L, "unmatched_first_occurrences", 1L), manifest.get("cell_read_join"));
        assertTrue(warnings.stream().anyMatch(s -> s.contains("--bins")));
        assertTrue(warnings.stream().anyMatch(s -> s.contains("--ta-repeats")));
    }

    @Test void annotateAnyInclusiveAmpliconEndAndSumEachHalfOpenTaIntersection() throws Exception {
        inputs(DELETION + TRANSLOCATION + "3\tY\tY\t100\t140\t+\t-\tduplication\t1\t1\n",
                T0 + "2,COLO320DM_T0,x,two\n3,COLO320DM_T0,x,three\n");
        options.put("bins", Files.writeString(work.resolve("bins.csv"), "chr,start,end,amplicon_id\n"
                + "8,1,10000,8:20-33\n8,10001,20000,8:20-33\n13,1,10000,13:280-300\n").toString());
        options.put("ta-repeats", Files.writeString(work.resolve("ta.bed"),
                "chr8\t20\t26\tAT\t2\t3.0\t95\t0\t30\nchr8\t15\t21\tTA\t2\t3.0\t95\t0\t30\n"
                + "chr8\t12\t18\tTA\t2\t3.0\t95\t0\t30\nchr8\t5\t13\tAT\t2\t4.0\t95\t0\t30\n"
                + "chr8\t0\t10\tTA\t2\t5.0\t95\t0\t30\nchrX\t55\t255\tTA\t2\t100.0\t95\t0\t30\n").toString());
        Path out = run();
        var rows = Files.readAllLines(out.resolve("support.tsv"));
        assertEquals("COLO320DM_T0\t2\t1\t1\ttranslocation\tNA\tTrue\t0\t8\tT0", rows.get(1));
        assertEquals("COLO320DM_T0\t3\t1\t1\tduplication\t40\tFalse\t0\t1\tT0", rows.get(2));
        // [10,20) intersects three intervals by 3, 6, and 5 bases. Do not merge them.
        assertEquals("COLO320DM_T0\t10\t1\t1\tdeletion\t10\tTrue\t14\t44\tT0", rows.get(3));
        assertTrue(warnings.isEmpty());
    }

    @Test void suppliedRepeatsWithoutBinsDoNotInventAmpliconMembership() throws Exception {
        inputs(DELETION, T0);
        options.put("ta-repeats", Files.writeString(work.resolve("ta.bed"), "chr8\t0\t50\nchr8\t0\t50\n").toString());
        assertTrue(Files.readAllLines(run().resolve("support.tsv")).get(1).contains("\t10\tNA\t20\t44\t"));
    }

    @Test void suppliedBinsWithoutRepeatsDoNotInventZeroOverlap() throws Exception {
        inputs(DELETION, T0);
        options.put("bins", Files.writeString(work.resolve("bins.csv"), "amplicon_id\n8:11-19\n").toString());
        assertTrue(Files.readAllLines(run().resolve("support.tsv")).get(1).contains("\t10\tFalse\tNA\t44\t"));
    }

    @Test void unmatchedCanonicalPredictionCannotBeAssignedAnEmptySampleTuple() throws IOException {
        inputs(DELETION, "999,COLO320DM_T0,x,one\n" + T0);
        assertTrue(assertThrows(IOException.class, this::run).getMessage().contains("no support"));
    }

    @Test void repeatedPredictionsAndUnmappedLibrariesFail() throws IOException {
        inputs(DELETION + DELETION, T0);
        assertTrue(assertThrows(IOException.class, this::run).getMessage().contains("Duplicate"));
        inputs(DELETION, T0.replace("_T0", "_unknown"));
        assertTrue(assertThrows(IOException.class, this::run).getMessage().contains("Unmapped"));
    }

    @Test void missingInputRetainsSkipSemantics() throws IOException {
        inputs(DELETION, T0);
        options.put("bins", work.resolve("absent.csv").toString());
        assertThrows(NoSuchFileException.class, this::run);
        options.remove("bins");
        options.put("read-cells", work.resolve("absent.csv.gz").toString());
        assertThrows(NoSuchFileException.class, this::run);
    }

    @Test void rejectsMalformedAnnotationCoordinates() throws IOException {
        inputs(DELETION, T0);
        options.put("bins", Files.writeString(work.resolve("bad.csv"), "amplicon_id\nchr8:10-20\n").toString());
        assertThrows(IOException.class, this::run);
        options.remove("bins");
        options.put("ta-repeats", Files.writeString(work.resolve("bad.bed"), "chr8\t20\t10\n").toString());
        assertThrows(IllegalArgumentException.class, this::run);
    }
}
