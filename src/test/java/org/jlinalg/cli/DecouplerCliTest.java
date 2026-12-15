/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.zip.GZIPOutputStream;
import static org.junit.jupiter.api.Assertions.*;

class DecouplerCliTest {
    @TempDir Path dir;

    private Path file(String name, String contents) throws IOException {
        Path path = dir.resolve(name);
        if (name.endsWith(".gz")) {
            try (var stream = new GZIPOutputStream(Files.newOutputStream(path))) {
                stream.write(contents.getBytes(java.nio.charset.StandardCharsets.UTF_8));
            }
        } else Files.writeString(path, contents);
        return path;
    }

    private int run(String name, String... args) {
        var options = new ArrayList<>(List.of("pseudobulk", "--metadata", dir.resolve("cells.tsv").toString(),
                "--edition", "1.5.0", "--out", dir.resolve(name).toString(), "--min-cells", "1", "--min-counts", "1"));
        options.addAll(List.of(args));
        return DecouplerCli.run(options.toArray(String[]::new), System.out, System.err);
    }

    @Test void denseAndUnsortedSparseAgreeAfterCoalescingAndBarcodeAlignment() throws IOException {
        file("cells.tsv", "cell\tsample\ttype\tcohort\ttechnical\nextra\tx\tB\tx\t0\nc2\tS1\tT\tCA\t2\nc3\tS2\tB\tNY\t3\nc1\tS1\tT\tCA\t1\n");
        Path dense = file("input.tsv.gz", "cell\tz\tb\ta\nc1\t2\t0\t3\nc2\t0\t0\t5\nc3\t1\t0\t0\n");
        Path mtx = file("input.mtx.gz", "%%MatrixMarket matrix coordinate integer general\n% shuffled, split (3,1)\n3 3 6\n3 2 5\n1 3 1\n3 1 1\n1 1 2\n3 1 2\n2 1 0\n");
        Path genes = file("genes.tsv", "z\tZ\tGene Expression\nb\tB\tGene Expression\na\tA\tGene Expression\n");
        Path ids = file("ids.tsv", "c1\nc2\nc3\n");
        assertEquals(0, run("dense", "--counts", dense.toString(), "--group-col", "type"));
        assertEquals(0, run("sparse", "--mtx", mtx.toString(), "--features", genes.toString(), "--barcodes", ids.toString(), "--group-col", "type"));
        for (String table : List.of("counts.tsv", "proportions.tsv", "profiles.tsv", "membership.tsv", "metadata.tsv"))
            assertArrayEquals(Files.readAllBytes(dir.resolve("dense/" + table)), Files.readAllBytes(dir.resolve("sparse/" + table)));
        assertEquals(List.of("profile\ta\tz", "S2_B\t0.0\t1.0", "S1_T\t8.0\t2.0"), Files.readAllLines(dir.resolve("dense/counts.tsv")));
        assertEquals(List.of("profile\ta\tz", "S2_B\t0.0\t1.0", "S1_T\t1.0\t0.5"), Files.readAllLines(dir.resolve("dense/proportions.tsv")));
        assertEquals(List.of("cell\tsample\tgroup\tprofile", "c1\tS1\tT\tS1_T", "c2\tS1\tT\tS1_T", "c3\tS2\tB\tS2_B"), Files.readAllLines(dir.resolve("dense/membership.tsv")));
        assertEquals(List.of("profile\tsample\ttype\tcohort\tpsbulk_n_cells\tpsbulk_counts", "S2_B\tS2\tB\tNY\t1\t1.0", "S1_T\tS1\tT\tCA\t2\t10.0"), Files.readAllLines(dir.resolve("dense/metadata.tsv")));
        assertFalse(Files.exists(dir.resolve("sparse/canonical-matrix")));
    }

    @Test void compositeGroupingAndSampleOnlyUseOriginalProfileIdentifiers() throws IOException {
        file("cells.tsv", "cell\tsample\ttype\tsite\nc1\ts2\tF\tgut\nc2\ts2\tB\tgut\n");
        Path counts = file("counts.tsv", "cell\tg\nc1\t3\nc2\t1\n");
        assertEquals(0, run("composite", "--counts", counts.toString(), "--group-cols", "type,site"));
        assertEquals(List.of("profile\tg", "s2_B_gut\t1.0", "s2_F_gut\t3.0"), Files.readAllLines(dir.resolve("composite/counts.tsv")));
        assertTrue(Files.readString(dir.resolve("composite/metadata.tsv")).contains("\ttype_site\t"));
        assertEquals(0, run("samples", "--counts", counts.toString(), "--group-col", "sample"));
        assertEquals(List.of("profile\tg", "s2\t4.0"), Files.readAllLines(dir.resolve("samples/counts.tsv")));
        assertFalse(Files.readString(dir.resolve("samples/metadata.tsv")).contains("\ttype\t"));
    }

    @Test void failedJoinAndMissingInputReportDifferentActionsAndPublishNoPartialTables() throws IOException {
        file("cells.tsv", "cell\tsample\nc1\ts1\n");
        Path counts = file("wrong.tsv", "cell\tg\nunknown\t12\n");
        assertEquals(2, run("bad", "--counts", counts.toString()));
        assertTrue(Files.readString(dir.resolve("bad/WARNINGS.md")).contains("No cell metadata for unknown"));
        assertFalse(Files.exists(dir.resolve("bad/counts.tsv")));
        assertEquals(3, run("missing", "--counts", dir.resolve("no.tsv").toString()));
        assertTrue(Files.readString(dir.resolve("missing/WARNINGS.md")).contains("Restore"));
        assertFalse(Files.exists(dir.resolve("missing/metadata.tsv")));
    }
}
