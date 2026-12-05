/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.sequence;

import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertThrows;

class BiostringsPeptideTest {
    @TempDir Path directory;

    @Test void preservesOverlappingHitsRepeatedRowsAndNoMatches() throws IOException {
        Path fasta = directory.resolve("proteins.fa.gz");
        try (var output = new GZIPOutputStream(Files.newOutputStream(fasta))) {
            output.write(">p1 human protein\nAA\nAAX*\n>p2\nABZ\n".getBytes(StandardCharsets.UTF_8));
        }
        Path queries = directory.resolve("queries.tsv.gz");
        try (var output = new GZIPOutputStream(Files.newOutputStream(queries))) {
            output.write((BiostringsPeptide.QUERIES + "\nq\tp1\tAAA\nq\tp1\tAAA\nx\tp1\tX*\n"
                    + "x\tp2\tX\n").getBytes(StandardCharsets.UTF_8));
        }
        Path result = directory.resolve("out.tsv");
        assertEquals(4, BiostringsPeptide.locate(fasta, queries, result));
        assertEquals(List.of(BiostringsPeptide.OUTPUT, "1\tq\tp1\tAAA\t1\t3\tmultiple",
                "1\tq\tp1\tAAA\t2\t4\tmultiple", "2\tq\tp1\tAAA\t1\t3\tmultiple",
                "2\tq\tp1\tAAA\t2\t4\tmultiple", "3\tx\tp1\tX*\t5\t6\tmatched",
                "4\tx\tp2\tX\t\t\tunmatched"), Files.readAllLines(result));
    }

    @Test void rejectsMissingTargetsDuplicateFastaIdsAndDecoratedPeptides() throws IOException {
        Path fasta = directory.resolve("proteins.fa");
        Path queries = directory.resolve("queries.tsv");
        Path result = directory.resolve("out.tsv");
        Files.writeString(fasta, ">p\nAA\n");
        for (String row : List.of("q\tp2\tAA", "q\tp\t", "q\tp\tAApc2_NP5", "q\tp\ta", "\tp\tAA")) {
            Files.writeString(queries, BiostringsPeptide.QUERIES + "\n" + row + "\n");
            assertThrows(IOException.class, () -> BiostringsPeptide.locate(fasta, queries, result));
        }
        Files.writeString(queries, BiostringsPeptide.QUERIES + "\nq\tp\tA\n");
        Files.writeString(fasta, ">p\nAA\n>p description\nA\n");
        assertThrows(IOException.class, () -> BiostringsPeptide.locate(fasta, queries, result));
    }
}
