/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.nio.file.Files;
import java.nio.file.Path;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class DropEstMatrixQcTest {
    @TempDir Path dir;

    private int run(String coordinates, String orientation, String name, boolean grouped) throws Exception {
        Files.writeString(dir.resolve("matrix"), "%%MatrixMarket matrix coordinate real general\n% fixture\n" + coordinates);
        Files.writeString(dir.resolve("cells"), "c1\nc2\nc3\n");
        Files.writeString(dir.resolve("genes"), "0,\"a,b\"\n1,\"a,b\"\n");
        var args = new java.util.ArrayList<>(java.util.List.of("matrix-qc", "--matrix", dir.resolve("matrix").toString(),
                "--cells", dir.resolve("cells").toString(), "--genes", dir.resolve("genes").toString(), "--orientation", orientation,
                "--out", dir.resolve(name).toString()));
        if (grouped) {
            Files.writeString(dir.resolve("groups"), "cell_id\tgroup\nc2\t7S\nc1\t4S\nc3\t4S\n");
            args.addAll(java.util.List.of("--groups", dir.resolve("groups").toString()));
        }
        return DropEstMatrixQc.run(args.toArray(String[]::new), System.out, System.err);
    }

    @Test void preservesDuplicateGeneLabelsAndCoalescesCoordinateRepeats() throws Exception {
        assertEquals(0, run("2 3 4\n2 2 2e0\n1 1 3\n2 2 1\n1 3 0\n","genes-by-cells","a",true));
        assertEquals("gene_index\tgene\tmolecules\texpressing_cells\n0\ta,b\t3\t1\n1\ta,b\t3\t1\n",
                Files.readString(dir.resolve("a/genes.tsv")));
        assertTrue(Files.readString(dir.resolve("a/summary.tsv")).endsWith("\n3\t2\t6\t2\t4\t1\n"));
        assertTrue(Files.readString(dir.resolve("a/groups.tsv")).endsWith("4S\t2\t3\t1\n7S\t1\t3\t1\n"));
        assertTrue(Files.readString(dir.resolve("a/cells.tsv")).contains("2\tc3\t0\t0\t4S"));
        assertFalse(Files.exists(dir.resolve("a/canonical-work")));
    }

    @Test void transposeAndExactRawCounts() throws Exception {
        assertEquals(0, run("3 2 2\n2 1 5\n3 2 8\n","cells-by-genes","b",false));
        assertTrue(Files.readString(dir.resolve("b/summary.tsv")).endsWith("\n3\t2\t13\t2\t2\t0\n"));
        assertFalse(Files.exists(dir.resolve("b/groups.tsv")));
        assertEquals(2, run("3 2 1\n2 1 0.5\n","cells-by-genes","bad",false));
        assertFalse(Files.exists(dir.resolve("bad/cells.tsv")));
    }
}
