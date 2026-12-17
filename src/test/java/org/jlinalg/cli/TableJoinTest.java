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

class TableJoinTest {
    @TempDir Path tmp;
    private final List<String> warnings = new ArrayList<>();
    private final Map<String,Object> meta = new LinkedHashMap<>();

    private static final TableFrame LEFT = new TableFrame(List.of("id","n"), List.of(
            List.of("b","x1"), List.of("a","x2"), List.of("b","x3"), List.of("c","x4")));
    private static final TableFrame RIGHT = new TableFrame(List.of("n","id"), List.of(
            List.of("y1","d"), List.of("y2","b"), List.of("y3","a"),
            List.of("y4","b"), List.of("y5","e")));
    private static final List<String> HEADER = List.of("id","n.x","n.y");
    private static final List<List<String>> MATCHED = List.of(
            List.of("b","x1","y2"), List.of("b","x1","y4"), List.of("a","x2","y3"),
            List.of("b","x3","y2"), List.of("b","x3","y4"));

    private TableFrame join(TableFrame left, TableFrame right, Map<String,String> opts) throws IOException {
        Path dir = Files.createTempDirectory(tmp, "join");
        meta.clear();
        warnings.clear();
        TableJoin.run(left, right, dir, opts, meta, warnings);
        try (var table = AnalysisFileSupport.open(dir.resolve("table.tsv"))) {
            return new TableFrame(table.getHeaderNames(), table.stream().map(r -> r.toList()).toList());
        }
    }

    @Test void defaultLeftPreservesFileOrderAndCountsAllPairs() throws Exception {
        var expected = new ArrayList<>(MATCHED);
        expected.add(List.of("c","x4","NA"));
        assertEquals(new TableFrame(HEADER, expected), join(LEFT, RIGHT, Map.of("by","id")));
        assertEquals(3, meta.get("matched_left_rows"));
        assertEquals(3, meta.get("matched_right_rows"));
        assertEquals(5L, meta.get("matched_pairs"));
        assertEquals(6, meta.get("output_rows"));
        assertEquals(1, warnings.size());
        assertTrue(warnings.get(0).contains("--relationship many-to-many"));
    }

    @Test void innerRightAndFullKeepLeftOrderThenUnmatchedRight() throws Exception {
        for (String type : List.of("inner","right","full")) {
            var expected = new ArrayList<>(MATCHED);
            if (type.equals("full")) expected.add(List.of("c","x4","NA"));
            if (!type.equals("inner")) {
                expected.add(List.of("d","NA","y1"));
                expected.add(List.of("e","NA","y5"));
            }
            var opts = Map.of("by","id", "type",type, "relationship","many-to-many");
            assertEquals(new TableFrame(HEADER, expected), join(LEFT, RIGHT, opts));
            assertTrue(warnings.isEmpty());
        }
    }

    @Test void filteringJoinsKeepOnlyOriginalColumnsAndRows() throws Exception {
        assertEquals(new TableFrame(LEFT.names(), LEFT.rows().subList(0,3)),
                join(LEFT, RIGHT, Map.of("by","id","type","semi")));
        assertTrue(warnings.isEmpty());
        assertEquals(new TableFrame(LEFT.names(), LEFT.rows().subList(3,4)),
                join(LEFT, RIGHT, Map.of("by","id","type","anti")));
        assertTrue(warnings.isEmpty());
    }

    @Test void compositeKeysCoalesceByNameAndHandleMissingParts() throws Exception {
        var left = new TableFrame(List.of("k","v","t"), List.of(
                List.of("NA","q","1"), List.of("","r","0"), List.of("01","s","0")));
        var right = new TableFrame(List.of("t","k","extra"), List.of(
                List.of("1","NA","a"), List.of("0","","b"), List.of("0","1","c")));
        var names = List.of("k","v","t","extra");
        var blank = List.of("","r","0","b");
        var leadingZero = List.of("01","s","0","NA");
        var one = List.of("1","NA","0","c");
        assertEquals(new TableFrame(names, List.of(List.of("NA","q","1","a"), blank, leadingZero, one)),
                join(left, right, Map.of("by","t,k", "type","full")));
        assertEquals(new TableFrame(names, List.of(List.of("NA","q","1","NA"), blank, leadingZero,
                        List.of("NA","NA","1","a"), one)),
                join(left, right, Map.of("by","t,k", "type","full", "na-matches","never")));
    }

    @Test void tupleKeysDoNotCollideOnEmbeddedTabs() throws Exception {
        var names = List.of("a","b");
        var first = List.of("X\tY","Z");
        var second = List.of("X","Y\tZ");
        var left = new TableFrame(names, List.of(first, second));
        var right = new TableFrame(names, List.of(second));
        assertEquals(right, join(left, right, Map.of("by","a,b", "type","inner")));
    }

    private static TableFrame keys(String... values) {
        return new TableFrame(List.of("id"), java.util.Arrays.stream(values).map(v -> List.of(v)).toList());
    }

    @Test void warnsOnDifferentRepeatedKeysAcrossInputs() throws Exception {
        assertEquals(keys("A","A","B","B"),
                join(keys("A","A","B"), keys("A","B","B"), Map.of("by","id")));
        assertEquals(1, warnings.size());
        assertTrue(warnings.get(0).contains("many-to-many"));
    }

    @Test void explicitCardinalitiesCheckOnlyRowsThatMatch() throws Exception {
        var oneOne = Map.of("by","id", "relationship","one-to-one");
        var oneMany = Map.of("by","id", "relationship","one-to-many");
        var manyOne = Map.of("by","id", "relationship","many-to-one");
        var one = keys("A");
        var many = keys("A","A");
        assertEquals(keys("A","B","B"), join(keys("A","B","B"), keys("A","C","C"), oneOne));
        assertEquals(many, join(one, many, oneMany));
        assertEquals(many, join(many, one, manyOne));
        assertThrows(IOException.class, () -> join(one, many, manyOne));
        assertThrows(IOException.class, () -> join(many, one, oneMany));
        assertThrows(IOException.class, () -> join(one, many, oneOne));
        assertThrows(IOException.class, () -> join(many, one, oneOne));
    }

    @Test void unmatchedMissingKeysDoNotViolateCardinality() throws Exception {
        var missing = keys("NA","NA");
        assertEquals(keys("NA","NA","NA","NA"), join(missing, missing,
                Map.of("by","id","type","full","na-matches","never","relationship","one-to-one")));
        assertEquals(0L, meta.get("matched_pairs"));
        assertTrue(warnings.isEmpty());
    }

    @Test void emptyAndDisjointInputsKeepHeaders() throws Exception {
        assertEquals(keys(), join(keys("X"), keys("Y"), Map.of("by","id","type","inner")));
        assertEquals(keys(), join(keys(), keys("Y"), Map.of("by","id")));
        assertEquals(keys("a","b"), join(keys(), keys("a","b"), Map.of("by","id","type","right")));
        assertEquals(keys("a","b"), join(keys("a","b"), keys(), Map.of("by","id","type","anti")));
    }

    @Test void rejectAmbiguousNamesBeforeWriting() {
        var left = new TableFrame(List.of("id","n","n.x"), List.of(List.of("a","b","c")));
        assertThrows(IOException.class, () -> TableJoin.run(left, RIGHT, tmp, Map.of("by","id"), meta, warnings));
        assertFalse(Files.exists(tmp.resolve("table.tsv")));
    }

    @Test void mappedKeysKeepLeftNameAndRightOrder() throws Exception {
        var left = new TableFrame(List.of("cluster","n"), LEFT.rows());
        var right = new TableFrame(List.of("n","biosample"), RIGHT.rows());
        var expected = new ArrayList<>(MATCHED);
        expected.add(List.of("c","x4","NA"));
        var options = Map.of("by","cluster", "right-by","biosample", "relationship","many-to-many");
        assertEquals(new TableFrame(List.of("cluster","n.x","n.y"), expected), join(left, right, options));
        assertEquals(List.of("cluster"), meta.get("by"));
        assertEquals(List.of("biosample"), meta.get("right_by"));
    }

    @Test void mappedCompositeKeysCoalesceRightOnlyValuesInLeftColumnOrder() throws Exception {
        var left = new TableFrame(List.of("id","p","group"), List.of(List.of("a","x","1")));
        var right = new TableFrame(List.of("number","label","q"),
                List.of(List.of("2","b","y"), List.of("3","c","z")));
        for (String type : List.of("right","full")) {
            var rows = new ArrayList<List<String>>();
            if (type.equals("full")) rows.add(List.of("a","x","1","NA"));
            rows.add(List.of("b","NA","2","y"));
            rows.add(List.of("c","NA","3","z"));
            var options = Map.of("by","group,id", "right-by","number,label", "type",type);
            assertEquals(new TableFrame(List.of("id","p","group","q"), rows), join(left, right, options));
        }
    }

    @Test void mappedKeyNameOverlapsDoNotDropPayload() throws Exception {
        var left = new TableFrame(List.of("id","tag"), List.of(List.of("L","x")));
        var right = new TableFrame(List.of("id","tag"), List.of(List.of("y","L"), List.of("z","R")));
        var opts = Map.of("by","id", "right-by","tag", "type","full");
        assertEquals(new TableFrame(List.of("id","tag","id.y"), List.of(
                List.of("L","x","y"), List.of("R","NA","z"))), join(left, right, opts));
        var ambiguous = new TableFrame(List.of("id","tag","id.y"), List.of(List.of("L","x","w")));
        assertThrows(IOException.class, () -> join(ambiguous, right, opts));
    }

    @Test void mappedKeysRequireACompleteUnambiguousPairing() {
        for (String value : List.of("n,id", "", "missing")) {
            assertThrows(IOException.class, () -> join(LEFT, RIGHT, Map.of("by","id","right-by",value)));
        }
        assertThrows(IOException.class, () -> join(LEFT, RIGHT, Map.of("by","id,n","right-by","id,id")));
    }

    @Test void badSelectorsAndOptionsFail() {
        assertThrows(IOException.class, () -> join(LEFT, RIGHT, Map.of()));
        for (var opts : List.of(Map.of("by","no"), Map.of("by","id,id"), Map.of("by",""),
                Map.of("by","id","type","cross"), Map.of("by","id","na-matches","all"),
                Map.of("by","id","relationship","many"))) {
            assertThrows(IOException.class, () -> join(LEFT, RIGHT, opts));
        }
    }
}
