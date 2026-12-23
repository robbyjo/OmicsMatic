/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import org.jlinalg.cli.Ggplot2Layer.Mark;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class Ggplot2BarsTest {
    @TempDir Path root;
    private final List<String> warnings = new ArrayList<>();

    private List<Mark> layer(String geom, String table, String... args) throws IOException {
        var options = new HashMap<>(Map.of("geom",geom,"x","x"));
        if (geom.equals("col")) options.put("y","y");
        for (int i=0; i<args.length; i+=2) options.put(args[i],args[i+1]);
        Path file = Files.writeString(root.resolve("bars.tsv"), table);
        return Ggplot2Layer.calculate(geom, Ggplot2Table.read(file,options), options, warnings);
    }

    private static void vertical(Mark m, double min, double max, double y) {
        assertEquals(min, m.ymin, 1e-12);
        assertEquals(max, m.ymax, 1e-12);
        assertEquals(y, m.y, 1e-12);
    }

    private static void horizontal(Mark m, double min, double max) {
        assertEquals(min, m.xmin, 1e-12);
        assertEquals(max, m.xmax, 1e-12);
        assertEquals((min + max) / 2, m.x, 1e-12);
    }

    @Test void unweightedCountsPreserveSourceAndDistinguishPropFromFill() throws Exception {
        String data = "x\tf\nB\tb\nA\ta\nA\tb\nA\ta\n";
        var bars = layer("bar",data,"fill","f","position","fill");
        assertEquals(List.of(2,3,1), bars.stream().map(m -> m.source).toList());
        Mark a = bars.get(0);
        assertEquals(2, a.count);
        assertEquals(2, a.barValue);
        assertEquals(2, a.barRows);
        assertEquals(0, a.n);
        assertEquals(1, a.barX);
        assertEquals(1, a.prop);
        horizontal(a, .55, 1.45);
        vertical(a, 1.0/3, 1, 1);
        vertical(bars.get(1), 0, 1.0/3, 1.0/3);
        vertical(bars.get(2), 0, 1, 1);
        assertTrue(warnings.isEmpty());
    }

    @Test void weightedCountsAreSortedAndNormalizedWithinPanelAndGroup() throws Exception {
        String data = "x\tg\tp\tw\n12\ta\tP\t-2\n0\ta\tP\t1.25\n-0\ta\tP\t.75\n"
                + "4\ta\tP\t-4\n4\tb\tP\t6\n0\ta\tQ\t9\n";
        var bars = layer("bar",data,"weight","w","group","g","facet","p","position","identity");
        assertEquals(List.of(2,4,1,5,6), bars.stream().map(m -> m.source).toList());
        assertArrayEquals(new double[]{2,-4,-2,6,9}, bars.stream().mapToDouble(m -> m.count).toArray(), 1e-12);
        assertArrayEquals(new double[]{.25,-.5,-.25,1,1}, bars.stream().mapToDouble(m -> m.prop).toArray(), 1e-12);
        assertEquals(2, bars.get(0).barRows);
        horizontal(bars.get(0), -1.8, 1.8);
        horizontal(bars.get(1), 2.2, 5.8);
        vertical(bars.get(1), -4, 0, -4);
        assertTrue(warnings.isEmpty());
    }

    @Test void missingWeightsDoNotEraseBinsAndMissingXDoesNotEnterGroupTotals() throws Exception {
        var bars = layer("bar","x\tw\n1\tNA\n2\t3\nNA\t100\n1\tNA\n","weight","w");
        assertEquals(2, bars.size());
        assertEquals(2, bars.get(0).barRows);
        assertEquals(0, bars.get(0).count);
        assertEquals(0, bars.get(0).prop);
        assertEquals(1, bars.get(1).prop);
        assertTrue(warnings.stream().anyMatch(s -> s.contains("missing x")));
        assertTrue(warnings.stream().anyMatch(s -> s.contains("missing weights")));
    }

    @Test void signedStacksKeepTiesStableAndPutZeroInPositiveStack() throws Exception {
        String data = "x\tf\ty\nA\ta\t2\nA\tb\t3\nA\tb\t4\nA\ta\t-1\nA\tb\t-3\nA\ta\t0\n";
        var bars = layer("col",data,"fill","f");
        assertEquals(6, bars.size());
        vertical(bars.get(0), 7, 9, 9);
        vertical(bars.get(1), 0, 3, 3);
        vertical(bars.get(2), 3, 7, 7);
        vertical(bars.get(3), -4, -3, -3);
        vertical(bars.get(4), -3, 0, 0);
        vertical(bars.get(5), 9, 9, 9);
        assertEquals(-1, bars.get(3).barValue);
        assertEquals(1, bars.get(3).barRows);
        assertTrue(Double.isNaN(bars.get(3).count));
        assertTrue(Double.isNaN(bars.get(3).prop));
        var reversed = layer("col",data,"fill","f","position","fill","reverse-stack","true");
        vertical(reversed.get(0), 0, 2.0/9, 2.0/9);
        vertical(reversed.get(1), 2.0/9, 5.0/9, 5.0/9);
        vertical(reversed.get(2), 5.0/9, 1, 1);
        vertical(reversed.get(3), -.25, 0, 0);
        vertical(reversed.get(4), -1, -.25, -.25);
        vertical(reversed.get(5), 2.0/9, 2.0/9, 2.0/9);
    }

    @Test void dodgeUsesOnlyObservedGroupsAtEachXAndPanel() throws Exception {
        String data = "x\ty\tg\tp\nA\t-1\tc\tP\nA\t2\ta\tP\nA\t3\tc\tP\nB\t9\tb\tP\nA\t4\ta\tQ\n";
        var bars = layer("col",data,"group","g","facet","p","position","dodge","bar-width",".8");
        horizontal(bars.get(0), 1, 1.4);
        horizontal(bars.get(1), .6, 1);
        horizontal(bars.get(2), 1, 1.4);
        horizontal(bars.get(3), 1.6, 2.4);
        horizontal(bars.get(4), .6, 1.4);
        assertEquals(1, bars.get(0).barX);
        vertical(bars.get(0), -1, 0, -1);
    }

    @Test void countResolutionIncludesZeroAndColumnResolutionDependsOnVersion() throws Exception {
        String data = "x\ty\tp\n2\t1\tP\n8\t2\tP\n4\t3\tQ\n10\t4\tQ\n";
        horizontal(layer("bar",data,"facet","p").get(0), 1.1, 2.9);
        horizontal(layer("bar","x\n2\n8\n").get(0), 1.1, 2.9);
        horizontal(layer("col",data,"facet","p").get(0), -.7, 4.7);
        horizontal(layer("col",data,"facet","p","stat-version","3.4.2").get(0), 1.1, 2.9);
        horizontal(layer("bar","x\n7\n7\n").get(0), 6.55, 7.45);
    }

    @Test void fillZeroAndTinyTotalsAreReleaseSpecific() throws Exception {
        String data = "x\tw\nA\t1\nA\t-1\nB\t1e-10\n";
        var current = layer("bar",data,"weight","w","position","fill");
        assertTrue(Double.isNaN(current.get(0).prop));
        vertical(current.get(0), 0, 0, 0);
        vertical(current.get(1), 0, 1e-10, 1e-10);
        assertTrue(warnings.stream().anyMatch(s -> s.contains("undefined")));
        warnings.clear();
        var old = layer("bar",data,"weight","w","position","fill","stat-version","3.4.2");
        assertTrue(Double.isNaN(old.get(0).y));
        assertTrue(Double.isNaN(old.get(0).ymin));
        assertTrue(Double.isNaN(old.get(0).ymax));
        vertical(old.get(1), 0, 1, 1);
        assertTrue(warnings.stream().anyMatch(s -> s.contains("3.4.2")));
    }

    @Test void invalidSettingsAndUnsupportedMappingsFailWithGuidance() {
        String data = "x\ty\tg\tf\n2\t1\ta\tB\n1\t2\ta\tA\n";
        for (String value : List.of("0","-1","NaN","Infinity","wide"))
            assertThrows(IOException.class, () -> layer("bar",data,"bar-width",value));
        assertThrows(IOException.class, () -> layer("bar",data,"position","dodge2"));
        assertThrows(IOException.class, () -> layer("bar",data,"reverse-stack","yes"));
        assertThrows(IOException.class, () -> layer("bar",data,"position","identity","reverse-stack","true"));
        assertThrows(IOException.class, () -> layer("bar",data,"group","g","fill","f"));
        assertThrows(IOException.class, () -> layer("bar",data,"x-transform","log10"));
        assertThrows(IOException.class, () -> layer("col",data,"y-limits","0,3"));
        assertThrows(IOException.class, () -> layer("col","x\ty\n1\tNA\n"));
        assertThrows(IOException.class, () -> layer("col","x\ty\nA\tlow\n"));
        assertThrows(IOException.class, () -> layer("bar","x\tw\n1\t1e308\n1\t1e308\n","weight","w"));
    }
}
