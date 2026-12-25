/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import java.io.*;
import java.nio.file.*;
import java.util.List;

import static org.junit.jupiter.api.Assertions.*;

class SeuratQcSparseTest {
    @TempDir Path tmp;
    int n;
    static final String FEATURES = "id1\tMT-A\tGene Expression\nid2\tX\tGene Expression\n"
            + "id3\tX\tGene Expression\nid4\tERCC-001\tGene Expression\n";
    static final String COUNTS = "4 3 7\n1 1 1\n2 1 5\n3 1 4\n4 1 5\n1 2 0\n2 2 5\n3 2 6\n";

    private Path run(Path samples,int code) throws IOException {
        Path dest = tmp.resolve("out"+n++);
        var data = new ByteArrayOutputStream();
        try (var stream = new PrintStream(data)) {
            int status = SeuratGroupsCli.run(new String[]{"qc","--samples",samples.toString(),
                    "--spike-ins","exclude","--min-features","2","--min-counts","10","--max-counts","11",
                    "--max-percent-mt","10","--out",dest.toString()},stream,stream);
            assertEquals(code, status, data.toString());
        }
        if (code != 0) {
            assertFalse(Files.exists(dest.resolve("sample-qc.tsv")));
            assertTrue(Files.readString(dest.resolve("WARNINGS.md")).contains("FAIL2"));
        }
        return dest;
    }

    private Path matrix(String entries, String genes, int code) throws IOException {
        Files.writeString(tmp.resolve("counts.mtx"),"%%MatrixMarket matrix coordinate real general\n% demo\n"+entries);
        Files.writeString(tmp.resolve("genes"),genes);
        Files.writeString(tmp.resolve("cells"),"A\nB\nC\n");
        return run(Files.writeString(tmp.resolve("samples"),"dataset\tfile\tgenes\tcells\ns\tcounts.mtx\tgenes\tcells\n"),code);
    }

    @Test void retainsOriginalIdsAndAllZeroColumnsInAuditOnly() throws IOException {
        Path result=matrix(COUNTS.replace("1 1 1\n","1 1 1.00e0\n"),FEATURES,0);
        assertEquals(List.of("id1\tMT-A","id2\tX","id3\tX"), Files.readAllLines(result.resolve("s/genes.tsv")));
        assertEquals(List.of("A","B"),Files.readAllLines(result.resolve("s/cells.tsv")));
        assertTrue(Files.readString(result.resolve("cell-qc.tsv")).contains("s\tC\t0\t0\tNA\tfalse"));
        var rows=Files.readAllLines(result.resolve("s/matrix.mtx"));
        assertEquals(List.of("3 2 5","1 1 1","2 1 5","3 1 4","2 2 5","3 2 6"),rows.subList(2,rows.size()));
        Path twice=run(result.resolve("retained.tsv"),0);
        for (String p : List.of("matrix.mtx","genes.tsv","cells.tsv"))
            assertEquals(-1,Files.mismatch(result.resolve("s/"+p),twice.resolve("s/"+p)));
    }

    @Test void rejectsAmbiguousIdsAndMixedFeatureTypes() throws IOException {
        matrix(COUNTS,FEATURES.replace("id3","id2"),2);
        matrix(COUNTS,FEATURES.replaceFirst("Gene Expression","Antibody Capture"),2);
    }

    @Test void rejectsFractionalOrNegativeCountsBeforeRounding() throws IOException {
        matrix(COUNTS.replace("2 2 5","2 2 5.00000000000000001"),FEATURES,2);
        matrix(COUNTS.replace("2 2 5","2 2 -1"),FEATURES,2);
    }

    @Test void rejectsUnsortedDuplicateAndIncorrectlyDeclaredRecords() throws IOException {
        matrix(COUNTS.replace("2 1 5\n3 1 4","3 1 4\n2 1 5"),FEATURES,2);
        matrix(COUNTS.replace("2 2 5","1 2 5"),FEATURES,2);
        matrix(COUNTS.replace("4 3 7","4 3 8"),FEATURES,2);
        matrix(COUNTS.replace("4 3 7","4 2 7"),FEATURES,2);
    }

    @Test void rejectsDatasetPathTraversalAndCaseCollisions() throws IOException {
        matrix(COUNTS,FEATURES,0);
        for (String rows : List.of("../other\tcounts.mtx\tgenes\tcells\n",
                "s\tcounts.mtx\tgenes\tcells\nS\tcounts.mtx\tgenes\tcells\n"))
            run(Files.writeString(tmp.resolve("samples"),"dataset\tfile\tgenes\tcells\n"+rows),2);
        assertFalse(Files.exists(tmp.resolve("other")));
    }
}
