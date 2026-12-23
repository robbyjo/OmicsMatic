/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.sequence;

import java.util.*;
import org.junit.jupiter.api.Test;

import static org.jlinalg.sequence.SeuratIntegrationFeatures.select;
import static org.junit.jupiter.api.Assertions.*;

final class SeuratIntegrationFeaturesTest {
    private static Map<String, Integer> ranked(String universe, String order) {
        var map = new LinkedHashMap<String, Integer>();
        for (String id : universe.split("")) map.put(id, 1 + order.indexOf(id));
        return map;
    }

    private static List<String> selected(List<SeuratIntegrationFeatures.Result> results) {
        return results.stream().filter(r -> r.rank() > 0).map(SeuratIntegrationFeatures.Result::feature).toList();
    }

    @Test void medianSortPoolsAllFrequenciesAboveCutoff() {
        // Verified with Seurat 5.6.0 SelectIntegrationFeatures, LC_COLLATE=C.
        var datasets = List.of(ranked("ABCDEF", "BACD"), ranked("ABCDEF", "CBA"), ranked("ABCDEF", "DACF"));
        assertEquals(List.of("A", "C", "B", "D"), selected(select(datasets, 4)));
        var all = select(datasets, 5);
        assertEquals(List.of("B", "A", "D", "C", "F"), selected(all));
        assertEquals(new SeuratIntegrationFeatures.Result("B", 3, 2, 1.5, 1), all.get(0));
        assertEquals(new SeuratIntegrationFeatures.Result("A", 3, 3, 2, 2), all.get(1));
        assertEquals(new SeuratIntegrationFeatures.Result("F", 3, 1, 4, 5), all.get(4));
        assertEquals(5, all.size()); // E was never variable.
        assertEquals(all, select(datasets, Integer.MAX_VALUE));
    }

    @Test void cutoffTiesIncludeAllCandidatesBeforeTruncating() {
        var datasets = List.of(ranked("ABCFX", "BX"), ranked("ABCFX", "BAF"), ranked("ABCFX", "CB"));
        var result = select(datasets, 2);
        assertEquals(List.of("B", "C"), selected(result));
        assertEquals(List.of("B", "C", "A", "X", "F"), result.stream().map(r -> r.feature()).toList());
        assertEquals(List.of(1, 2, 0, 0, 0), result.stream().map(r -> r.rank()).toList());
    }

    @Test void equalMediansRetainFrequencyThenCOrder() {
        var lists = List.of(ranked("zacb", "bza"), ranked("zacb", "az"), ranked("zacb", "cz"));
        assertEquals(List.of("z", "a", "b"), selected(select(lists, 3)));
        var reversed = List.of(ranked("ZXDA", "ZAXD"), ranked("ZXDA", "DXAZ"));
        assertEquals(List.of("A", "D", "X", "Z"), selected(select(reversed, 4)));
    }

    @Test void absentFeatureCannotCompeteButKeepsItsOriginalRankForReview() {
        var lists = List.of(ranked("ABCH", "HAB"), ranked("ABC", "BAC"));
        var result = select(lists, 9);
        assertEquals(List.of("A", "B", "C"), selected(result));
        assertEquals(new SeuratIntegrationFeatures.Result("H", 1, 1, 1, 0), result.get(3));
        assertEquals(new SeuratIntegrationFeatures.Result("C", 2, 1, 3, 3), result.get(2));
        assertEquals(2, result.get(0).medianRank());
        assertThrows(UnsupportedOperationException.class, result::clear);
    }

    @Test void preservesLiteralNamesAndUtf8Ordering() {
        String bmp = "\uE000", astral = "\uD800\uDC00";
        var lists = List.of(Map.of(bmp, 1, astral, 2, "ABC.1", 3, "ABC-1", 4),
                            Map.of(bmp, 4, astral, 3, "ABC.1", 2, "ABC-1", 1));
        assertEquals(List.of("ABC-1", "ABC.1", bmp, astral), selected(select(lists, 4)));
        assertEquals(List.of("Z", "F", "C"), selected(select(List.of(ranked("CFZ", "ZFC")), 4)));
    }

    @Test void rejectsAbsentSharedFeaturesAndInvalidSettings() {
        assertThrows(IllegalArgumentException.class, () -> select(null, 1));
        assertThrows(IllegalArgumentException.class, () -> select(List.of(), 1));
        assertThrows(IllegalArgumentException.class, () -> select(List.of(Map.of()), 1));
        assertThrows(IllegalArgumentException.class, () -> select(List.of(Map.of("A", 1)), 0));
        assertThrows(IllegalArgumentException.class, () -> select(List.of(Map.of("A", 1), Map.of("B", 1)), 1));
        var second = new TreeMap<String, Integer>(String.CASE_INSENSITIVE_ORDER);
        second.put("A", 1);
        assertThrows(IllegalArgumentException.class, () -> select(List.of(Map.of("a", 1), second), 1));
    }

    @Test void rejectsBadRanksAndIdentifiersWithoutRepair() {
        for (Map<String, Integer> invalid : List.of(Map.of("A", 0), Map.of("A", -1),
                Map.of("A", 1, "B", 1), Map.of("A", 1, "B", 3, "C", 0), Map.of("A", Integer.MAX_VALUE),
                Map.of(" ", 1), Map.of("A\nB", 1), Map.of("\uDC00", 1)))
            assertThrows(IllegalArgumentException.class, () -> select(List.of(invalid), 1));
        var missing = new HashMap<String, Integer>();
        missing.put(null, 1);
        assertThrows(IllegalArgumentException.class, () -> select(List.of(missing), 1));
        missing.clear();
        missing.put("A", null);
        assertThrows(IllegalArgumentException.class, () -> select(List.of(missing), 1));
    }
}
