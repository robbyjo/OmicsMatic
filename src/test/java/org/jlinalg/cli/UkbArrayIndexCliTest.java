/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import static org.junit.jupiter.api.Assertions.*;

class UkbArrayIndexCliTest {
    @TempDir Path tmp;
    private final ByteArrayOutputStream errors = new ByteArrayOutputStream();
    private static final String HEADER = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";
    private int invoke(Path input, Path out) {
        return UkbArrayIndexCli.run(new String[]{"--input", input.toString(), "--out", out.toString()},
                new PrintStream(OutputStream.nullOutputStream()), new PrintStream(errors));
    }

    private void failure(Path input, int code, String token) throws Exception {
        Path out = tmp.resolve("failed");
        assertEquals(code, invoke(input, out));
        assertTrue(errors.toString().contains(token));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(token));
        assertTrue(Files.readString(out.resolve("analysis-status.json")).contains("\"exit_code\":" + code));
        assertFalse(Files.exists(out.resolve("array.vcf.gz")));
        assertFalse(Files.exists(out.resolve("array.vcf.gz.tbi")));
        assertFalse(Files.exists(out.resolve("results")));
    }

    @Test void missing() throws Exception { failure(tmp.resolve("missing.vcf"), 3, "SKIP3"); }

    @Test void malformedLateRow() throws Exception {
        failure(Files.writeString(tmp.resolve("bad.vcf"), HEADER + "1\t30\t.\tC\tA\t.\tPASS\t.\n"
                + "1\t28\t.\tC\tT\t.\tPASS\t.\n"), 2, "FAIL2");
    }

    @Test void emptySelection() throws Exception {
        Path out = tmp.resolve("empty");
        assertEquals(0, invoke(Files.writeString(tmp.resolve("empty.vcf"), HEADER), out));
        assertTrue(errors.toString().contains("NO_RESULT"));
        assertTrue(Files.readString(out.resolve("analysis-status.json")).contains("NO_RESULT"));
    }

    @Test void outputsFormAPairAndCannotBeReplaced() throws Exception {
        Path out = tmp.resolve("new");
        Path input = Files.writeString(tmp.resolve("array.vcf"), HEADER + "7\t500\t.\tT\tA\t.\tPASS\t.\n");
        assertEquals(0, invoke(input, out), errors::toString);
        assertTrue(Files.readString(out.resolve("analysis-status.json")).contains("completed"));
        String manifest = Files.readString(out.resolve("manifest.yaml"));
        assertTrue(manifest.contains("input_sha256") && manifest.contains("tbi_sha256") && manifest.contains("bgzf_sha256"));
        byte[] original = Files.readAllBytes(out.resolve("array.vcf.gz"));
        byte[] index = Files.readAllBytes(out.resolve("array.vcf.gz.tbi"));
        Files.writeString(input, HEADER);
        assertEquals(2, invoke(input, out));
        assertArrayEquals(original, Files.readAllBytes(out.resolve("array.vcf.gz")));
        assertArrayEquals(index, Files.readAllBytes(out.resolve("array.vcf.gz.tbi")));
    }
}
