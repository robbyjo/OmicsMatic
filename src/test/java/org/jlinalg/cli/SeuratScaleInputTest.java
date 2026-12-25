/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.jlinalg.cli.AnalysisFileSupport.Pin;

class SeuratScaleInputTest {
    private static final String EXPRESSION = "cell\t01\t1\tthird\nc2\t2\t6\t0\nc1\t1.5\t1\t2.5\nc0\t0\t4\t0\n";
    private static final String FEATURES = "gene\nthird\n01\n";
    private static final String GENES = "01\tA\tGene Expression\n1\tB\tGene Expression\n"
            + "third\tB\tGene Expression\nadt\tD\tAntibody Capture\n";
    private static final String CELLS = "c2\nc1\nc0\n";
    // Unsorted. The two fragments at (1,2) sum to 1.5. The ADT is a separate library.
    private static final String MATRIX = "%%MatrixMarket matrix coordinate real general\n4 3 10\n"
            + "4 1 100\n2 3 4\n1 2 0.5\n1 1 2\n2 2 1\n1 2 1\n3 2 2.5\n2 1 6\n4 2 50\n3 3 0\n";
    @TempDir Path dir;
    private Path work;
    private final Map<String,Object> manifest = new HashMap<>();

    @BeforeEach void setup() throws IOException {
        work = Files.createDirectory(dir.resolve("work"));
        Files.writeString(work.resolve("prior"), "leave intact");
    }

    private SeuratScaleInput.Data read(Map<String,String> files, String... options) throws IOException {
        var pins = new HashMap<String,Pin>();
        var opts = new HashMap<String,String>();
        for (var entry : files.entrySet()) {
            Path file = Files.writeString(dir.resolve(entry.getKey() + ".txt"), entry.getValue());
            opts.put(entry.getKey(), file.toString());
            pins.put(entry.getKey(), Pin.read(file));
        }
        for (int i = 0; i < options.length; i += 2) opts.put(options[i], options[i + 1]);
        manifest.clear();
        try {
            return SeuratScaleInput.read(opts, pins, work, manifest);
        } finally {
            try (var paths = Files.list(work)) {
                assertEquals(List.of(work.resolve("prior")), paths.toList());
            }
            assertEquals("leave intact", Files.readString(work.resolve("prior")));
        }
    }

    private static Map<String,String> sparse(String genes, String cells, String matrix) {
        return Map.of("matrix", matrix, "genes", genes, "cells", cells, "features", FEATURES);
    }

    @Test void columnTotalsPrecedeOrderedSelectionAndExcludeOtherModalities() throws IOException {
        var dense = read(Map.of("expression", EXPRESSION, "features", FEATURES), "normalize", "log");
        assertEquals(List.of("c2", "c1", "c0"), dense.cells());
        assertEquals(List.of("third", "01"), dense.genes());
        assertEquals(2, dense.byGene().length);
        assertArrayEquals(new double[]{0, Math.log1p(5000), 0}, dense.byGene()[0], 1e-14);
        assertArrayEquals(new double[]{Math.log1p(2500), Math.log1p(3000), 0}, dense.byGene()[1], 1e-14);
        assertEquals(10000, manifest.get("scale_factor"));
        var matrix = read(sparse(GENES, CELLS, MATRIX), "normalize", "log", "feature-type", "Gene Expression");
        assertEquals(dense.cells(), matrix.cells());
        assertEquals(dense.genes(), matrix.genes());
        for (int g = 0; g < 2; g++) assertArrayEquals(dense.byGene()[g], matrix.byGene()[g]);
        assertEquals(3, manifest.get("input_genes"));
        assertEquals(2, manifest.get("selected_genes"));
        assertEquals(1, manifest.get("excluded_other_features"));
    }

    @Test void customLogScaleAndDefaultRawOrientation() throws IOException {
        var all = Map.of("expression", EXPRESSION);
        var raw = read(all);
        assertEquals(List.of("01", "1", "third"), raw.genes());
        assertArrayEquals(new double[]{2, 1.5, 0}, raw.byGene()[0]);
        assertArrayEquals(new double[]{6, 1, 4}, raw.byGene()[1]);
        assertArrayEquals(new double[]{0, 2.5, 0}, raw.byGene()[2]);
        assertFalse(manifest.containsKey("scale_factor"));
        var log = read(all, "normalize", "log", "scale-factor", "4");
        assertArrayEquals(new double[]{Math.log1p(3), Math.log1p(0.8), Math.log1p(4)}, log.byGene()[1], 1e-14);
    }

    @Test void signedValuesAreAllowedOnlyWhereTheOperationAllowsThem() throws IOException {
        String signed = EXPRESSION.replace("\t6\t", "\t-6\t");
        assertEquals(-6, read(Map.of("expression", signed)).byGene()[1][0]);
        assertThrows(IOException.class, () -> read(Map.of("expression", signed), "use-umi", "true"));
        var selected = Map.of("expression", signed, "features", FEATURES);
        assertThrows(IOException.class, () -> read(selected, "use-umi", "true"));
        assertThrows(IOException.class, () -> read(selected, "normalize", "log"));
        var hidden = sparse(GENES, CELLS, MATRIX.replace("2 1 6", "2 1 -1"));
        assertThrows(IOException.class, () -> read(hidden, "feature-type", "Gene Expression", "normalize", "log"));
        var negative = sparse(GENES, CELLS, MATRIX.replace("1 1 2", "1 1 -2"));
        assertEquals(-2, read(negative, "feature-type", "Gene Expression").byGene()[1][0]);
        assertThrows(IOException.class, () -> read(negative, "feature-type", "Gene Expression", "use-umi", "true"));
    }

    @Test void rejectIncompatibleOptionsAndInvalidScales() {
        var dense = Map.of("expression", EXPRESSION);
        assertThrows(IOException.class, () -> read(dense, "feature-type", "Gene Expression"));
        assertThrows(IOException.class, () -> read(dense, "normalize", "unknown"));
        assertThrows(IOException.class, () -> read(dense, "scale-factor", "10000"));
        assertThrows(IOException.class, () -> read(dense, "normalize", "log", "use-umi", "true"));
        for (String scale : List.of("0", "-1", "1.25", "NaN", "2147483648"))
            assertThrows(IOException.class, () -> read(dense, "normalize", "log", "scale-factor", scale));
        assertThrows(IOException.class, () -> read(Map.of("matrix", MATRIX, "genes", GENES)));
        assertThrows(IOException.class, () -> read(Map.of("expression", EXPRESSION, "cells", CELLS)));
    }

    @Test void rejectBadIdentifiersMissingValuesAndMalformedSelection() {
        for (String expr : List.of(EXPRESSION.replace("c0\t", "c1\t"), EXPRESSION.replace("c2\t", " c2\t"),
                EXPRESSION.replace("third", "01"), EXPRESSION.replace("third", "third "),
                EXPRESSION.replace("\t6\t", "\tNaN\t"), EXPRESSION.replace("\t6\t", "\t"))) {
            assertThrows(IOException.class, () -> read(Map.of("expression", expr, "features", FEATURES)));
        }
        for (String list : List.of("gene\n", "feature\n01\n", "gene\trank\n01\t1\n", "gene\n01\n01\n",
                "gene\n01 \n", "gene\nabsent\n"))
            assertThrows(IOException.class, () -> read(Map.of("expression", EXPRESSION, "features", list)));
    }

    @Test void logRequiresAUsableTotalForEveryCell() {
        var dense = Map.of("expression", EXPRESSION.replace("c0\t0\t4\t0", "c0\t0\t0\t0"));
        assertThrows(IOException.class, () -> read(dense, "normalize", "log"));
        var sparse = sparse(GENES, CELLS, MATRIX.replace("2 3 4", "2 3 0"));
        assertThrows(IOException.class, () -> read(sparse, "feature-type", "Gene Expression", "normalize", "log"));
    }

    @Test void rejectMixedUntypedAndMalformedSparseInputsAndCleanScratch() {
        assertThrows(IOException.class, () -> read(sparse(GENES, CELLS, MATRIX)));
        assertThrows(IOException.class, () -> read(sparse("01\n1\nthird\nadt\n", CELLS, MATRIX),
                "feature-type", "Gene Expression"));
        var reserved = Map.of("matrix", MATRIX, "genes", GENES.replace("third", "cell"), "cells", CELLS);
        assertThrows(IOException.class, () -> read(reserved, "feature-type", "Gene Expression"));
        for (var files : List.of(sparse(GENES.replace("third", "01"), CELLS, MATRIX),
                sparse(GENES, CELLS.replace("c0", "c1"), MATRIX),
                sparse(GENES, CELLS, MATRIX.replace("4 3 10", "4 3 11")),
                sparse(GENES, CELLS, MATRIX.replace("2 1 6", "2 1 Infinity"))))
            assertThrows(IOException.class, () -> read(files, "feature-type", "Gene Expression"));
    }
    @Test void negativeFragmentsCannotBeHiddenInDuplicateCoordinates() {
        String signed = MATRIX.replace("1 2 0.5", "1 2 -0.5");
        assertThrows(IOException.class, () -> read(sparse(GENES, CELLS, signed),
                "normalize","log","feature-type","Gene Expression"));
        assertThrows(IOException.class, () -> read(sparse(GENES, CELLS, signed),
                "use-umi","true","feature-type","Gene Expression"));
        assertThrows(IOException.class, () -> read(Map.of("genes", GENES.replace("third", "cell"),
                "cells", CELLS, "matrix", MATRIX), "feature-type","Gene Expression"));
    }
}
