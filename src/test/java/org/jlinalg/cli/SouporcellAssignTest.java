/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class SouporcellAssignTest {
    @TempDir Path dir;
    private static final String HEADER = "%%MatrixMarket matrix coordinate integer general\n";

    private Path file(String name, String text) throws IOException {
        Path path = dir.resolve(name);
        Files.writeString(path, text);
        return path;
    }

    @Test void alignedExplicitZerosAndGzipArePreserved() throws IOException {
        Path ref = dir.resolve("a.mtx.gz");
        try (var stream = new GZIPOutputStream(Files.newOutputStream(ref))) {
            stream.write((HEADER.replace("integer", "real")+"% old comment\n% another\n1 2 2\n1 2 0\n1 1 4\n").getBytes(java.nio.charset.StandardCharsets.UTF_8));
        }
        Path alt = file("alt", HEADER+"1 2 2\n1 2 7\n1 1 0\n");
        var barcodes = file("ids","B\nA\n");
        var work = Files.createDirectory(dir.resolve("work"));
        var input = SouporcellCountInputs.prepare(ref, alt, barcodes, work);
        assertEquals(List.of("B","A"), input.barcodes());
        assertEquals(HEADER+"%\n1 2 2\n1 2 0\n1 1 4\n", Files.readString(work.resolve("ref.mtx")));
        assertEquals(HEADER+"%\n1 2 2\n1 2 7\n1 1 0\n", Files.readString(work.resolve("alt.mtx")));
    }

    @Test void failsOnMisalignedPairsAndTruncation() throws IOException {
        Path ref = file("ref",HEADER+"1 2 2\n1 2 3\n1 1 0\n");
        Path alt = file("alt",HEADER+"1 2 2\n1 1 0\n1 2 7\n");
        Path ids = file("ids","C1\nC2\n");
        Path work = Files.createDirectory(dir.resolve("work"));
        assertTrue(assertThrows(IOException.class, () -> SouporcellCountInputs.prepare(ref,alt,ids,work)).getMessage().contains("coordinates differ"));
        Files.writeString(alt,HEADER+"1 2 2\n1 2 7\n");
        assertTrue(assertThrows(IOException.class, () -> SouporcellCountInputs.prepare(ref,alt,ids,work)).getMessage().contains("Truncated"));
    }

    @Test void checksOriginalOutputIdentityAndPreservesNonfiniteValues() throws IOException {
        Path raw = file("clusters_tmp.tsv","C2\t1\t-inf\t0\nC1\t0\t0\t-12.1\n");
        var warnings = new ArrayList<String>();
        SouporcellCli.verifyRows(raw, List.of("C2","C1"), 2, false, warnings);
        assertEquals(1,warnings.size());
        assertTrue(warnings.get(0).contains("nonfinite"));
        assertThrows(IOException.class, () -> SouporcellCli.verifyRows(raw, List.of("C1","C2"), 2, false, warnings));
    }

    @Test void missingRuntimeSkipsBothStagesWithRecoveryInstructions() throws IOException {
        Path m = file("counts", HEADER+"1 2 2\n1 1 1\n1 2 0\n"), ids = file("ids","C1\nC2\n");
        Path out = dir.resolve("skipped");
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log)) {
            assertEquals(3,SouporcellCli.run(new String[]{"assign","--ref",m.toString(),"--alt",m.toString(),"--barcodes",ids.toString(),
                    "--donors","2","--bin-dir",dir.resolve("missing-bin").toString(),"--out",out.toString()},stream,stream));
        }
        assertTrue(log.toString().contains("SKIP3"));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("--bin-dir"));
        assertFalse(Files.exists(out.resolve("results")));
        assertFalse(Files.exists(out.resolve(".work")));
    }
}
