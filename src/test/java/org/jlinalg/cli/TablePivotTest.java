/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class TablePivotTest {
    private static final TableFrame WIDE = new TableFrame(List.of("id","B","batch","A"),
            List.of(List.of("002","NA","x","1.00"), List.of("009","","y","0")));
    private static final TableFrame LONG = new TableFrame(List.of("id","name","value"),
            List.of(List.of("b","z","2"), List.of("a","q","NA"),
                    List.of("b","z","4"), List.of("a","q","7"), List.of("b","q","-1")));

    @TempDir Path dir;
    private final Map<String,Object> meta = new LinkedHashMap<>();
    private final List<String> warnings = new ArrayList<>();

    private TableFrame run(String mode, TableFrame input, Map<String,String> opts) throws IOException {
        Path output = Files.createTempDirectory(dir, "pivot");
        TablePivot.run(mode, input, output, opts, meta, warnings);
        try (var parsed = AnalysisFileSupport.open(output.resolve("table.tsv"))) {
            return new TableFrame(parsed.getHeaderNames(), parsed.stream().map(row -> row.toList()).toList());
        }
    }

    @Test void fastestUsesRequestedMeasureOrderAndRetainsText() throws Exception {
        var out = run("longer", WIDE, Map.of("columns","A,B","names-to","field","values-to","reading"));
        assertEquals(List.of("id","batch","field","reading"), out.names());
        assertEquals(List.of(List.of("002","x","A","1.00"), List.of("002","x","B","NA"),
                List.of("009","y","A","0"), List.of("009","y","B","")), out.rows());
        assertEquals(0L, meta.get("dropped_values"));
    }

    @Test void slowestMeltDropsOnlyMissingValues() throws Exception {
        var out = run("longer", WIDE, Map.of("columns","B,A","vary","slowest","drop-na","true"));
        assertEquals(List.of("id","batch","name","value"), out.names());
        assertEquals(List.of(List.of("009","y","B",""), List.of("002","x","A","1.00"),
                List.of("009","y","A","0")), out.rows());
        assertEquals(1L, meta.get("dropped_values"));
    }

    @Test void missingValuesCanLeaveHeaderOnly() throws Exception {
        var data = new TableFrame(List.of("A"), List.of(List.of("NA")));
        var out = run("longer", data, Map.of("columns","A","drop-na","true"));
        assertEquals(List.of("name","value"), out.names());
        assertTrue(out.rows().isEmpty());
    }

    @Test void customNamesAndIdsRoundTripQuotedFields() throws Exception {
        var data = new TableFrame(List.of("label","a","b"),
                List.of(List.of("ch\t1","#000","NA"), List.of("ch\"2","1.0","")));
        var flat = run("longer", data, Map.of("columns","a,b","names-to","key","values-to","val"));
        var out = run("wider", flat, Map.of("names-from","key","values-from","val","id-cols","label"));
        assertEquals(data, out);
    }

    @Test void firstSeenKeysAndLabelsKeepMissingDistinctFromFill() throws Exception {
        var data = new TableFrame(List.of("id","key","name","value","extra"),
                List.of(List.of("b","2","zz","NA","x"), List.of("a","1","a","3","y"),
                        List.of("b","2","a","","z")));
        var out = run("wider", data, Map.of("id-cols","key,id","fill","not measured"));
        assertEquals(List.of("key","id","zz","a"), out.names());
        assertEquals(List.of(List.of("2","b","NA",""), List.of("1","a","not measured","3")), out.rows());
        assertEquals(1L, meta.get("filled_cells"));
    }

    @Test void duplicateCellsRequireExplicitChoiceBeforePublication() {
        var ex = assertThrows(IOException.class,
                () -> TablePivot.run("wider", LONG, dir, Map.of(), meta, warnings));
        assertTrue(ex.getMessage().contains("--aggregate"));
        assertFalse(Files.exists(dir.resolve("table.tsv")));
    }

    @Test void countIncludesPresentNAAndFillIsOnlyForAbsentCells() throws Exception {
        var out = run("wider", LONG, Map.of("aggregate","count","fill","0"));
        assertEquals(List.of("id","z","q"), out.names());
        assertEquals(List.of(List.of("b","2","1"), List.of("a","0","2")), out.rows());
        assertEquals(2, meta.get("additional_rows_combined"));
        assertTrue(warnings.stream().anyMatch(s -> s.contains("count")));
    }

    @Test void numericAggregatePropagatesNA() throws Exception {
        for (String op : List.of("mean","sum")) {
            var out = run("wider", LONG, Map.of("aggregate",op,"fill","zero"));
            assertEquals(List.of(List.of("b",op.equals("mean")?"3.0":"6.0","-1.0"),
                    List.of("a","zero","NA")), out.rows());
        }
    }

    @Test void noIdsProducesOneRowWithNAHeader() throws Exception {
        var data = new TableFrame(List.of("name","value"),
                List.of(List.of("NA","7"), List.of("q","9")));
        var out = run("wider", data, Map.of());
        assertEquals(List.of("NA","q"), out.names());
        assertEquals(List.of(List.of("7","9")), out.rows());
        assertTrue(warnings.stream().anyMatch(s -> s.contains("NA")));
    }

    @Test void numericAggregationRejectsInvalidAndOverflowingValues() {
        for (String value : List.of("", "oops", "NaN", "Infinity", "1e308")) {
            var data = new TableFrame(List.of("name","value"),
                    List.of(List.of("x",value), List.of("x",value)));
            assertThrows(IOException.class, () -> run("wider", data, Map.of("aggregate","sum")));
        }
    }

    @Test void multipleValuesUseRequestedOrderAndVaryLabelsFastest() throws Exception {
        var data = new TableFrame(List.of("id","proportion_class","n","frequency"),
                List.of(List.of("b","first","low","0.60"), List.of("a","second","high","NA"),
                        List.of("b","second","","0.40")));
        var out = run("wider", data, Map.of("names-from","proportion_class",
                "values-from","frequency,n","fill","missing"));
        assertEquals(List.of("id","frequency_first","frequency_second","n_first","n_second"), out.names());
        assertEquals(List.of(List.of("b","0.60","0.40","low",""),
                List.of("a","missing","NA","missing","high")), out.rows());
        assertEquals(2L, meta.get("filled_cells"));
    }

    @Test void multipleValuesReduceWithinMeasureAndCountRepeatedRowsOnce() throws Exception {
        var data = new TableFrame(List.of("id","name","frequency","n"),
                List.of(List.of("a","Q","0.25","NA"), List.of("a","Q","0.75","6"),
                        List.of("a","P","0.5","3")));
        var out = run("wider", data, Map.of("values-from","frequency,n","aggregate","mean"));
        assertEquals(List.of("id","frequency_Q","frequency_P","n_Q","n_P"), out.names());
        assertEquals(List.of(List.of("a","0.5","0.5","NA","3.0")), out.rows());
        assertEquals(1, meta.get("additional_rows_combined"));
        var count = run("wider", data, Map.of("values-from","frequency,n","aggregate","count"));
        assertEquals(List.of(List.of("a","2","1","2","1")), count.rows());
        assertThrows(IOException.class, () -> run("wider", data, Map.of("values-from","frequency,n")));
    }

    @Test void rejectAmbiguousMultipleValueSelectionsAndGeneratedNames() {
        var data = new TableFrame(List.of("id","name","x","x_y"),
                List.of(List.of("a","y_z","1","2"), List.of("a","z","3","4")));
        for (String values : List.of("x,x_y","x,x","x,unknown","x,name")) {
            assertThrows(IOException.class, () -> run("wider", data, Map.of("values-from",values)));
        }
        var collision = new TableFrame(List.of("x_Q","name","x","y"), List.of(List.of("b","Q","4","1")));
        assertThrows(IOException.class, () -> run("wider", collision, Map.of("values-from","x,y")));
        assertThrows(IOException.class, () -> run("wider", collision, Map.of("values-from","x,y","id-cols","y")));
    }

    @Test void invalidSelectionsAndCollisionsAreRejected() {
        for (var opts : List.of(Map.of("columns","A,A"), Map.of("columns","unknown"),
                Map.of("columns","A","vary","wrong"), Map.of("columns","A","drop-na","yes"),
                Map.of("columns","A","names-to","value"), Map.of("columns","A","values-to","id"))) {
            assertThrows(IOException.class, () -> run("longer", WIDE, opts));
        }
        for (var opts : List.of(Map.of("id-cols","unknown"), Map.of("id-cols","value"),
                Map.of("names-from","value"), Map.of("aggregate","median"))) {
            assertThrows(IOException.class, () -> run("wider", LONG, opts));
        }
        for (String name : List.of("","id")) {
            var data = new TableFrame(LONG.names(), List.of(List.of("a",name,"5")));
            assertThrows(IOException.class, () -> run("wider", data, Map.of()));
        }
    }
}
