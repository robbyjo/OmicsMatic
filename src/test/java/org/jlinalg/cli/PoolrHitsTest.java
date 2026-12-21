/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.math.BigDecimal;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;

import static org.junit.jupiter.api.Assertions.*;

final class PoolrHitsTest {
    @TempDir Path tmp;
    private final List<String> warnings = new ArrayList<>();
    private final Map<String,Object> manifest = new HashMap<>();

    private Map<String,String> options(String input) throws IOException {
        var opts = new HashMap<String,String>();
        opts.put("hits", Files.writeString(tmp.resolve("data.tsv"), input).toString());
        return opts;
    }

    @Test void comparesEachStudyCutoffAndRetainsMissingRowsInPlace() throws Exception {
        var cutoffs = new LinkedHashMap<String,Double>();
        cutoffs.put("exact", 5e-8 / 18);
        cutoffs.put("printed", 2.8e-9);
        var opts = options("id\tp\n"
                + "a\t0\nb\t" + cutoffs.get("exact") + "\nc\t2.79e-9\nd\t2.8e-9\n"
                + "e\t5e-8\nf\t1e-6\ng\t1\nh\tNA\n");
        PoolrHits.run(opts, tmp, manifest, warnings, cutoffs);
        assertEquals(List.of(
                "id\tp\tgenome_wide\tsuggestive\tstudy_exact\tstudy_printed",
                "a\t0\t1\t1\t1\t1",
                "b\t" + cutoffs.get("exact") + "\t1\t1\t0\t1",
                "c\t2.79e-9\t1\t1\t0\t1",
                "d\t2.8e-9\t1\t1\t0\t0",
                "e\t5e-8\t0\t1\t0\t0",
                "f\t1e-6\t0\t0\t0\t0",
                "g\t1\t0\t0\t0\t0",
                "h\tNA\tNA\tNA\tNA\tNA"), Files.readAllLines(tmp.resolve("hits.tsv")));
        var counts = Files.readAllLines(tmp.resolve("hit-counts.tsv"));
        assertEquals("flag\tthreshold\trows\ttested\tmissing\tsignificant", counts.get(0));
        assertEquals(5, counts.size());
        String[] flags = {"genome_wide", "suggestive", "study_exact", "study_printed"};
        double[] values = {5e-8, 1e-6, cutoffs.get("exact"), 2.8e-9};
        int[] hits = {4, 5, 1, 3};
        for (int j = 0; j < flags.length; j++) {
            String[] fields = counts.get(j+1).split("\t");
            assertEquals(flags[j], fields[0]);
            assertEquals(0, BigDecimal.valueOf(values[j]).compareTo(new BigDecimal(fields[1])));
            assertTrue(counts.get(j+1).endsWith("\t8\t7\t1\t" + hits[j]));
        }
        assertEquals(8L, manifest.get("hits_rows"));
        assertEquals(1L, manifest.get("hits_missing"));
        assertEquals(FollowupSupport.hash(Path.of(opts.get("hits"))), manifest.get("hits_sha256"));
        assertEquals(1, warnings.size());
        assertTrue(warnings.get(0).contains("7 rows were tested"));
    }

    @Test void quotedFieldsCustomColumnAndStrictDecimalCutoffs() throws Exception {
        // The two P values straddle 0.1 and round to the same double.
        var opts = options("P\tannotation\tid\n"
                + "0.09999999999999999999\t\"one\ttwo\"\t01\n"
                + "0.10000000000000000001\t\t02\n");
        opts.put("p","P");
        opts.put("genome","0.10000000000000000001");
        opts.put("suggestive","0.10000000000000000002");
        PoolrHits.run(opts, tmp, manifest, warnings, Map.of("gao",.1));
        try (var table = AnalysisFileSupport.open(tmp.resolve("hits.tsv"), "P", "study_gao")) {
            var rows = table.getRecords();
            assertEquals(2, rows.size());
            assertEquals("one\ttwo", rows.get(0).get("annotation"));
            assertEquals("01", rows.get(0).get("id"));
            assertEquals("", rows.get(1).get("annotation"));
            assertEquals("1", rows.get(0).get("study_gao"));
            assertEquals("0", rows.get(1).get("study_gao"));
            assertEquals("0", rows.get(1).get("genome_wide"));
            assertEquals("1", rows.get(1).get("suggestive"));
        }
        assertTrue(warnings.isEmpty());
    }

    @Test void noObservationsTestedWhenEveryPIsMissing() throws Exception {
        PoolrHits.run(options("p\nNA\nNA\n"), tmp, manifest, warnings, Map.of("liji", .02));
        var counts = Files.readAllLines(tmp.resolve("hit-counts.tsv"));
        assertTrue(counts.subList(1,4).stream().allMatch(line -> line.endsWith("\t2\t0\t2\t0")));
        assertTrue(warnings.get(0).contains("0 rows were tested"));
    }

    @ParameterizedTest
    @ValueSource(strings={"NaN", "Infinity", "na", ".", "-1e-400", "1.00000000000000000001",
            "0x1.0p-3", "", "0.2\textra"})
    void rejectsBadRowsAfterValidRowsWithoutPublishingPartialFlags(String bad) throws Exception {
        var opts = options("id\tp\none\t0\ntwo\t" + bad + "\n");
        var e = assertThrows(IOException.class,
                () -> PoolrHits.run(opts, tmp, manifest, warnings, Map.of("x",.01)));
        assertTrue(e.getMessage().contains("row 2"), e.getMessage());
        try (var entries = Files.list(tmp)) {
            assertEquals(List.of(tmp.resolve("data.tsv")), entries.toList());
        }
    }

    @ParameterizedTest
    @ValueSource(strings={"id\tp\tp\n1\t.1\t.2\n", "p\tstudy_liji\n.1\t0\n",
            "p\tgenome_wide\n.3\t1\n", "p\t\"a\tb\"\n.5\t1\n", "p\t=1+2\n.7\t2\n",
            "id\tP\na\t.4\n", "p\n"})
    void invalidTablesFailTransactionWithoutResults(String input) throws Exception {
        var opts = options(input);
        Path result = tmp.resolve("out");
        opts.put("out",result.toString());
        try (var log = new PrintStream(new ByteArrayOutputStream())) {
            assertEquals(2, VariantScoreAnalysis.execute("poolr","meff",opts,log,log,
                    (dir,m,w) -> PoolrHits.run(opts,dir,m,w,Map.of("liji",.01))));
        }
        assertTrue(Files.readString(result.resolve("WARNINGS.md")).contains("FAIL2"));
        assertFalse(Files.exists(result.resolve("hits.tsv")));
        assertFalse(Files.exists(result.resolve("hit-counts.tsv")));
    }

    @Test void validatesLevelsBeforeClassifyingAnything() throws Exception {
        var opts = options("p\n0.1\n");
        for (String key : List.of("genome","suggestive")) {
            for (String invalid : List.of("NaN","-1e-8","0","1.01")) {
                opts.put(key,invalid);
                assertThrows(IOException.class,
                        () -> PoolrHits.run(opts,tmp,manifest,warnings,Map.of("gao",.02)));
            }
            opts.remove(key);
        }
        for (double invalid : new double[]{Double.NaN, Double.POSITIVE_INFINITY, -1, 0, 1.01})
            assertThrows(IOException.class,
                    () -> PoolrHits.run(opts,tmp,manifest,warnings,Map.of("gao",invalid)));
        assertThrows(IOException.class, () -> PoolrHits.run(opts,tmp,manifest,warnings,Map.of()));
        assertThrows(IOException.class, () -> PoolrHits.run(opts,tmp,manifest,warnings,Map.of("a\tb",.01)));
        assertFalse(Files.exists(tmp.resolve("hits.tsv")));
        assertFalse(Files.exists(tmp.resolve("hit-counts.tsv")));
    }
}
