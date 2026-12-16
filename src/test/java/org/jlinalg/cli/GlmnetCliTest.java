/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.security.MessageDigest;
import java.util.ArrayList;
import java.util.HexFormat;
import java.util.List;
import java.util.Map;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class GlmnetCliTest {
    @TempDir Path dir;

    private int run(String operation, Path input, Path output, String... flags) {
        var args = new ArrayList<>(List.of("glmnet", operation, "--data", input.toString(), "--family",
                "gaussian", "--out", output.toString()));
        args.addAll(List.of(flags));
        try (var sink = new PrintStream(new ByteArrayOutputStream())) {
            return JLinAlgCli.run(args.toArray(String[]::new), sink, sink);
        }
    }

    @Test void normalEntryPointPreservesIdentifiersAndHashesCompressedInput() throws Exception {
        Path matrix = dir.resolve("matrix.tsv.gz");
        byte[] bytes = ("sample_id\tfold\tresponse\tgene A\tNA\n"
                + "001\t1\t1\t1\t0\nNA\t2\t3\t1\t1\ncell Ω\t3\t2\t0\t1\n"
                + "004\t1\t5\t2\t1\n005\t2\t2\t0\t2\n006\t3\t4\t2\t2\n").getBytes(StandardCharsets.UTF_8);
        try (var out = new GZIPOutputStream(Files.newOutputStream(matrix))) { out.write(bytes); }
        Path output = dir.resolve("success");
        assertEquals(0, run("fit", matrix, output, "--lambdas", "1,0.1", "--alpha", "0.5", "--no-log", "--no-config"));
        assertFalse(Files.exists(dir.resolve("success.log")));
        assertTrue(Files.readString(output.resolve("predictions.tsv")).contains("001\t"));
        assertTrue(Files.readString(output.resolve("WARNINGS.md")).contains("individual observations"));
        String hash = HexFormat.of().formatHex(MessageDigest.getInstance("SHA-256").digest(Files.readAllBytes(matrix)));
        assertTrue(Files.readString(output.resolve("manifest.yaml")).contains(hash));
        byte[] previous = Files.readAllBytes(output.resolve("selection.tsv"));
        assertEquals(2, run("fit", matrix, output, "--lambdas", "1,0.1"));
        assertArrayEquals(previous, Files.readAllBytes(output.resolve("selection.tsv")));
    }

    @Test void reportsMissingPrerequisitesAndRejectsInvalidInputsWithoutResults() throws Exception {
        Path matrix = dir.resolve("missing.tsv"), skipped = dir.resolve("skipped");
        assertEquals(3, run("fit", matrix, skipped, "--lambdas", "1,0.1"));
        assertTrue(Files.readString(skipped.resolve("WARNINGS.md")).contains("SKIP3"));
        Files.writeString(matrix, "sample_id\tfold\tresponse\ta\tb\nx\t1\t0\t1\t1\ny\t2\t1\tNaN\t2\n");
        Path invalid = dir.resolve("invalid");
        assertEquals(2, run("fit", matrix, invalid, "--lambdas", "2,0.3"));
        assertTrue(Files.readString(invalid.resolve("WARNINGS.md")).contains("finite number in a on line 3"));
        assertFalse(Files.exists(invalid.resolve("path.tsv")));
    }

    @Test void stabilityMatrixUsesItsOwnHeaderAndRejectsDuplicateAlphas() throws Exception {
        Path matrix = dir.resolve("indicators.tsv");
        var text = new StringBuilder("sample_id\tresponse\tG1\tG2\n");
        for (int i = 0; i < 12; i++) text.append('s').append(i).append('\t').append(i).append("\t1\t0\n");
        Files.writeString(matrix, text);
        var input = GlmnetInput.read(matrix, Map.of("family", "gaussian"), true, true).data();
        assertEquals(0, input.folds().length);
        assertEquals(0, input.lambdas().length);
        assertArrayEquals(new String[]{"G1", "G2"}, input.featureNames());
        Path invalid = dir.resolve("duplicates");
        assertEquals(2, run("stability-original", matrix, invalid, "--alphas", "0.9,0.1,0.9"));
        assertTrue(Files.readString(invalid.resolve("WARNINGS.md")).contains("distinct"));
        for (String value : List.of("-1", "1.5", "2147483648")) {
            Path badOffset = dir.resolve("offset-" + value);
            assertEquals(2, run("stability-original", matrix, badOffset, "--prior-cv-calls", value));
            assertFalse(Files.exists(badOffset.resolve("stability.tsv")));
        }
    }

    @Test void rejectsDuplicateIdentifiersAndGapsInFolds() throws Exception {
        Path matrix = dir.resolve("input.tsv");
        String base = "sample_id\tfold\tresponse\ta\tb\nA\t1\t0\t0\t1\nB\t3\t1\t1\t0\n";
        var options = Map.of("family", "gaussian", "lambdas", "1,0.1");
        Files.writeString(matrix, base + "A\t3\t2\t0\t1\n");
        assertTrue(assertThrows(IOException.class, () -> GlmnetInput.read(matrix, options, false, false))
                .getMessage().contains("duplicate sample_id"));
        Files.writeString(matrix, base + "C\t3\t2\t0\t1\n");
        assertTrue(assertThrows(IOException.class, () -> GlmnetInput.read(matrix, options, false, false))
                .getMessage().contains("consecutive"));
    }
}
