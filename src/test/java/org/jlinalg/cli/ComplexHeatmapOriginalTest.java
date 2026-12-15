/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class ComplexHeatmapOriginalTest {
    @TempDir Path root;
    private Map<String,String> options() throws IOException {
        Path m=Files.writeString(root.resolve("source.tsv"),"id\tA\tB\nx\t1\t2\ny\t3\t4\n");
        return new HashMap<>(Map.of("matrix",m.toString()));
    }
    private void data() throws IOException {
        Files.writeString(root.resolve("row-order.tsv"),"position\tid\tgroup\n1\ty\tB\n2\tx\tA\n");
        Files.writeString(root.resolve("column-order.tsv"),"position\tid\tgroup\n1\tB\t\n2\tA\t\n");
        Files.writeString(root.resolve("matrix.tsv"),"id\tB\tA\ny\t4\t3\nx\tNA\t1\n");
        Files.writeString(root.resolve("heatmap.pdf"),"%PDF-1.4\n"+" ".repeat(45)+"\n%%EOF\n");
    }
    @Test void readsAxesThroughTheRenderedMatrixAndPdf() throws IOException {
        data();
        ComplexHeatmapOriginal.validateOutputs(root,2,2);
        Files.writeString(root.resolve("matrix.tsv"),"id\tA\tB\ny\t3\t4\nx\t1\t2\n");
        assertThrows(IOException.class,()->ComplexHeatmapOriginal.validateOutputs(root,2,2));
    }
    @Test void rejectsDuplicateOrdersAndTruncatedFigures() throws IOException {
        data();
        Files.writeString(root.resolve("row-order.tsv"),"position\tid\tgroup\n1\ty\tB\n2\ty\tB\n");
        assertThrows(IOException.class,()->ComplexHeatmapOriginal.validateOutputs(root,2,2));
        data();Files.writeString(root.resolve("heatmap.pdf"),"%PDF-1.4\n"+" ".repeat(45));
        assertThrows(IOException.class,()->ComplexHeatmapOriginal.validateOutputs(root,2,2));
    }
    @Test void expectedReleaseAndOrderConflictAreCheckedBeforeLaunch() throws Exception {
        Map<String,String> opts=options();
        opts.put("expected-version","unknown");
        assertThrows(IOException.class,()->ComplexHeatmapOriginal.run(opts,root,new HashMap<>(),new ArrayList<>()));
        opts.remove("expected-version");opts.put("row-order",opts.get("matrix"));opts.put("cluster-rows","true");
        assertThrows(IOException.class,()->ComplexHeatmapOriginal.run(opts,root,new HashMap<>(),new ArrayList<>()));
        assertFalse(Files.exists(root.resolve("matrix.tsv")));
    }
    @Test void unavailableRuntimeHasActionableSkip() throws IOException {
        var opts=options();opts.put("r-library",root.resolve("missing").toString());
        var e=assertThrows(VariantScoreAnalysis.Unavailable.class,()->ComplexHeatmapOriginal.run(opts,root,new HashMap<>(),new ArrayList<>()));
        assertTrue(e.getMessage().contains("ComplexHeatmap 2.6.2"));
        opts.remove("r-library");opts.put("matrix",root.resolve("absent").toString());
        assertThrows(VariantScoreAnalysis.Unavailable.class,()->ComplexHeatmapOriginal.run(opts,root,new HashMap<>(),new ArrayList<>()));
    }
}
