/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class SklearnTsneCliTest {
    @TempDir Path temp;

    @Test void scalesColumnsUsingPopulationVariance() {
        double[][] data = {{10,3}, {12,3}, {14,3}};
        assertEquals(1, SklearnTsneCli.prepare(data, true));
        assertArrayEquals(new double[]{-Math.sqrt(1.5),0}, data[0], 1e-15);
        assertArrayEquals(new double[]{0,0}, data[1], 1e-15);
        assertArrayEquals(new double[]{Math.sqrt(1.5),0}, data[2], 1e-15);
    }

    @Test void fitsCompressedMatrixAndReportsIterationBoundary() throws Exception {
        Path matrix = temp.resolve("input.tsv.gz");
        try (var gzip = new GZIPOutputStream(Files.newOutputStream(matrix))) {
            gzip.write("sample\tx\ty\n01\t2\t0\nNA\t0\t2\ns3\t1\t1\ns4\t2\t2\ns5\t3\t0\ns6\t0\t4\n".getBytes(StandardCharsets.UTF_8));
        }
        Path results = temp.resolve("fit");
        assertEquals(0, run(matrix, results, "--reference-version", "1.1.3", "--perplexity", "2",
                "--iterations", "250", "--seed", "4294967295", "--standardize", "zscore", "--verbose", "1"));
        assertEquals(List.of("sample","01","NA","s3","s4","s5","s6"),
                Files.readAllLines(results.resolve("embedding.tsv")).stream().map(line -> line.split("\\t")[0]).toList());
        assertTrue(Files.readString(results.resolve("WARNINGS.md")).contains("250"));
        assertTrue(Files.readString(results.resolve("fit.tsv")).contains("200.0"));
        assertTrue(Files.isRegularFile(results.resolve("progress.log")));
    }

    @Test void skipsUnavailableOriginalAndRejectsBadMatricesAndParameters() throws Exception {
        Path matrix = temp.resolve("matrix.tsv");
        assertEquals(3, run(matrix, temp.resolve("missing")));
        Files.writeString(matrix, "sample\tx\ty\na\t1\t2\nb\t3\t5\nc\t3\t7\n");
        Path skipped = temp.resolve("missing-python");
        assertEquals(3, run(matrix, skipped, "--method","exact","--perplexity","2",
                "--python", temp.resolve("unavailable-interpreter").toString()));
        assertTrue(Files.readString(skipped.resolve("WARNINGS.md")).contains("scikit-learn==1.7.1"));
        assertFalse(Files.exists(skipped.resolve("embedding.tsv")));
        assertEquals(2, run(matrix, temp.resolve("perplexity"), "--perplexity", "3"));
        assertEquals(2, run(matrix, temp.resolve("bad-seed"), "--seed", "4294967296"));
        Files.writeString(matrix, "sample\tx\ty\na\t1\t2\na\t3\t5\n");
        assertEquals(2, run(matrix, temp.resolve("duplicates"), "--perplexity", "1"));
        assertTrue(Files.readString(temp.resolve("duplicates/WARNINGS.md")).contains("distinct"));
    }

    private int run(Path matrix, Path output, String... options) {
        var args = new ArrayList<>(List.of("sklearn","tsne","--matrix",matrix.toString(),"--out",output.toString()));
        args.addAll(List.of(options));
        args.addAll(List.of("--no-config","--no-log"));
        try (var sink = new PrintStream(new ByteArrayOutputStream())) {
            return JLinAlgCli.run(args.toArray(String[]::new),sink,sink);
        }
    }
}
