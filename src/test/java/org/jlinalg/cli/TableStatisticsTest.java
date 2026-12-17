/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import org.apache.commons.csv.CSVRecord;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class TableStatisticsTest {
    @TempDir Path dir;
    private final List<String> warnings = new ArrayList<>();
    private final Map<String,Object> meta = new LinkedHashMap<>();

    private List<CSVRecord> run(TableFrame input, Map<String,String> opts) throws IOException {
        TableStatistics.run(input, dir, opts, meta, warnings);
        try (var parser = AnalysisFileSupport.open(dir.resolve("table.tsv"), "key", "n", "missing",
                "mean", "median", "variance", "sd", "mad", "q25", "q75")) {
            return parser.getRecords();
        }
    }

    private static void check(CSVRecord row, String name, double value) {
        assertEquals(value, Double.parseDouble(row.get(name)), 1e-12);
    }

    private static void undefined(CSVRecord row) {
        for (String k : List.of("mean","median","variance","sd","mad","q25","q75"))
            assertEquals("NA", row.get(k), k);
    }

    @Test void medianAbsoluteDeviationAndTypeSevenQuartiles() throws Exception {
        var data = new TableFrame(List.of("name","A","B","C","D"), List.of(
                List.of("#sample","4","1","13","2"), List.of("#sample","4","4","4","4")));
        var rows = run(data, Map.of("columns","A,B,C,D","id","name"));
        assertEquals(2, rows.size());
        CSVRecord r = rows.get(0);
        assertEquals("#sample", r.get("key"));
        assertEquals("4", r.get("n"));
        assertEquals("0", r.get("missing"));
        check(r,"mean",5);
        check(r,"median",3);
        check(r,"variance",30);
        check(r,"sd",Math.sqrt(30));
        check(r,"mad",2.2239);
        check(r,"q25",1.75);
        check(r,"q75",6.25);
        assertEquals("#sample", rows.get(1).get("key"));
        check(rows.get(1),"variance",0);
        check(rows.get(1),"mad",0);
        assertTrue(warnings.isEmpty());
        assertEquals(7,meta.get("quantile_type"));
        assertEquals("rows",meta.get("axis"));
    }

    @Test void columnOrderAndObservedCounts() throws Exception {
        var data = new TableFrame(List.of("A","note","C"), List.of(
                List.of("NA","ignore","5"), List.of("-1","x","1"), List.of("3","x","-3")));
        var rows = run(data, Map.of("columns","C,A","axis","columns","na-rm","true"));
        assertEquals(List.of("C","A"),rows.stream().map(r -> r.get("key")).toList());
        check(rows.get(0),"median",1);
        check(rows.get(0),"variance",16);
        check(rows.get(0),"q25",-1);
        check(rows.get(0),"q75",3);
        check(rows.get(0),"mad",5.9304);
        assertEquals("2",rows.get(1).get("n"));
        assertEquals("1",rows.get(1).get("missing"));
        check(rows.get(1),"mean",1);
        check(rows.get(1),"variance",8);
        assertTrue(warnings.isEmpty());
    }

    @Test void defaultPropagatesNAWithoutHidingCounts() throws Exception {
        var data = new TableFrame(List.of("A","B"), List.of(List.of("3","NA"), List.of("NA","NA")));
        var rows = run(data, Map.of("columns","A,B"));
        assertEquals("1",rows.get(0).get("key"));
        assertEquals("2",rows.get(1).get("key"));
        assertEquals("1",rows.get(0).get("n"));
        assertEquals("0",rows.get(1).get("n"));
        assertEquals("2",rows.get(1).get("missing"));
        rows.forEach(TableStatisticsTest::undefined);
        assertTrue(warnings.stream().anyMatch(s -> s.contains("--na-rm true")));
    }

    @Test void removalLeavesSingletonOrEmptyGroups() throws Exception {
        var data = new TableFrame(List.of("A","B"), List.of(List.of("NA","-2"), List.of("NA","NA")));
        var rows = run(data, Map.of("columns","A,B","na-rm","true"));
        CSVRecord one = rows.get(0);
        for (String k : List.of("mean","median","q25","q75")) check(one,k,-2);
        check(one,"mad",0);
        assertEquals("NA",one.get("sd"));
        assertEquals("NA",one.get("variance"));
        undefined(rows.get(1));
        assertEquals(2,warnings.size());
    }

    @Test void numericalRangeAndCancellation() throws Exception {
        var data = new TableFrame(List.of("a","b","c"), List.of(
                List.of("1e16","1","-1e16"), List.of("1e308","1e308","1e308"),
                List.of("1000000000001","1000000000002","1000000000003"), List.of("0.1","0.1","0.1")));
        var rows = run(data, Map.of("columns","a,b,c"));
        check(rows.get(0),"mean",1.0/3.0);
        check(rows.get(1),"mean",1e308);
        check(rows.get(1),"variance",0);
        check(rows.get(2),"variance",1);
        check(rows.get(2),"mad",1.4826);
        assertEquals(0.0, Double.parseDouble(rows.get(3).get("variance")));
    }

    @Test void invalidNumericCellStillFailsBesideNA() throws Exception {
        for (String bad : List.of("",".","na","NaN","Infinity","-Infinity","1e999","wrong")) {
            var data = new TableFrame(List.of("A","B"), List.of(List.of("NA",bad)));
            var error = assertThrows(IOException.class, () -> run(data, Map.of("columns","A,B")));
            assertTrue(error.getMessage().contains("row 1, column B"));
        }
        assertFalse(Files.exists(dir.resolve("table.tsv")));
    }

    @Test void invalidOptionsAndRangeFailBeforeWriting() {
        var data = new TableFrame(List.of("A","B"),List.of(List.of("-1e308","1e308")));
        for (Map<String,String> options : List.of(Map.<String,String>of(),
                Map.of("columns","unknown"), Map.of("columns","A","axis","all"),
                Map.of("columns","A","na-rm","yes"), Map.of("columns","A","id","missing"),
                Map.of("columns","B","axis","columns","id","A"), Map.of("columns","A,B")))
            assertThrows(IOException.class, () -> run(data, options));
        assertFalse(Files.exists(dir.resolve("table.tsv")));
    }
}
