/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.net.Proxy;
import java.net.ProxySelector;
import java.net.SocketAddress;
import java.net.URI;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.concurrent.atomic.AtomicBoolean;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.api.parallel.Isolated;
import static org.junit.jupiter.api.Assertions.*;

/** Offline admission checks only. Neither a model nor a Guppy runtime is needed. */
@Isolated("Temporarily deny network requests through the JVM proxy selector")
class RerioModelTest {
    private static final String NAME = "res_dna_r941_min_modbases-all-context_v001";
    @TempDir Path root;

    private static String call(int expected, String... args) {
        // Even an erroneous interpretation of --download false must never contact the host.
        var original = ProxySelector.getDefault();
        var attempted = new AtomicBoolean();
        var bytes = new ByteArrayOutputStream();
        try (var log = new PrintStream(bytes, true, StandardCharsets.UTF_8)) {
            ProxySelector.setDefault(new ProxySelector() {
                @Override public List<Proxy> select(URI uri) {
                    attempted.set(true);
                    throw new AssertionError("Unexpected network request in an offline test");
                }
                @Override public void connectFailed(URI uri, SocketAddress address, IOException error) {
                    attempted.set(true);
                    throw new AssertionError(error);
                }
            });
            assertEquals(expected, RerioModel.run(java.util.Arrays.copyOfRange(args, 1, args.length), log, log), bytes::toString);
        } finally {
            ProxySelector.setDefault(original);
        }
        assertFalse(attempted.get());
        return bytes.toString(StandardCharsets.UTF_8);
    }

    private String rejected(String name, int exit, String... options) throws IOException {
        Path out = root.resolve(name);
        var args = new ArrayList<>(List.of("rerio", "--out", out.toString()));
        args.addAll(List.of(options));
        String log = call(exit, args.toArray(String[]::new));
        assertFalse(Files.exists(out.resolve("model.tsv")), log);
        assertFalse(Files.exists(out.resolve("basecall_models")), log);
        assertFalse(Files.exists(out.resolve("work")), log);
        String marker = exit == 3 ? "SKIP3" : "FAIL2";
        assertTrue(log.contains(marker), log);
        if (exit == 2 && !Files.exists(out)) return log; // Option parsing can fail before staging.
        String warning = Files.readString(out.resolve("WARNINGS.md"));
        assertTrue(warning.contains(marker), warning);
        String status = Files.readString(out.resolve("analysis-status.json"));
        assertTrue(status.contains("\"exit_code\":" + exit), status);
        assertTrue(status.contains(exit == 3 ? "\"skipped\"" : "\"failed\""), status);
        return warning;
    }

    @Test void helpNamesTheResearchRestrictionAndSourceChoices() {
        String help = call(0, "rerio", "--help");
        for (String option : List.of("rerio", "--archive", "--installed", "--download", "--research-use"))
            assertTrue(help.contains(option), help);
    }

    @Test void requireExactlyOneSourceAndRejectDisabledDownload() throws IOException {
        rejected("none", 2, "--research-use", "true");
        rejected("ambiguous", 2, "--archive", root.resolve("missing.tgz").toString(),
                "--installed", root.resolve("missing").toString(), "--research-use", "true");
        rejected("disabled", 2, "--download", "false", "--research-use", "true");
    }

    @Test void absentOrDeclinedConsentSkipsBeforeReadingEvenAnInvalidArchive() throws IOException {
        Path archive = Files.writeString(root.resolve(NAME + ".tgz"), "invalid");
        String omitted = rejected("omitted", 3, "--archive", archive.toString());
        String declined = rejected("declined", 3, "--archive", archive.toString(),
                "--research-use", "false", "--verify-only", "true");
        for (String warning : List.of(omitted, declined))
            assertTrue(warning.contains("--research-use"), warning);
        assertEquals("invalid", Files.readString(archive));
    }

    @Test void missingLocalSourcesSkipWithoutFallingBackToDownload() throws IOException {
        rejected("no-archive", 3, "--archive", root.resolve("missing.tgz").toString(), "--research-use", "true");
        rejected("no-directory", 3, "--installed", root.resolve("absent").toString(), "--research-use", "true");
    }

    @Test void invalidArchiveAndGzipWithNonTarPayloadFailWithoutPublishing() throws IOException {
        Path archive = Files.writeString(root.resolve(NAME + ".tgz"), "invalid");
        rejected("invalid", 2, "--archive", archive.toString(), "--research-use", "true");
        try (var gzip = new GZIPOutputStream(Files.newOutputStream(archive))) {
            gzip.write("synthetic invalid content".getBytes(StandardCharsets.UTF_8));
        }
        byte[] before = Files.readAllBytes(archive);
        rejected("invalid-gzip-content", 2, "--archive", archive.toString(),
                "--research-use", "true", "--verify-only", "true");
        assertArrayEquals(before, Files.readAllBytes(archive));
    }

    @Test void expectedFileNamesAloneCannotQualifyAnInstallation() throws IOException {
        Path dir = Files.createDirectory(root.resolve("installed"));
        Path cfg = Files.writeString(dir.resolve(NAME + ".cfg"), "synthetic");
        Path jsn = Files.writeString(dir.resolve(NAME + ".jsn"), "{}");
        rejected("bad-installation", 2, "--installed", dir.toString(), "--research-use", "true");
        assertEquals("synthetic", Files.readString(cfg));
        assertEquals("{}", Files.readString(jsn));
    }

    @Test void existingOutputAndReceiptArePreserved() throws IOException {
        Path out = Files.createDirectory(root.resolve("existing"));
        Path receipt = Files.writeString(out.resolve("model.tsv"), "retain this receipt");
        Path model = Files.createDirectories(out.resolve("basecall_models")).resolve(NAME + ".cfg");
        Files.writeString(model, "retain this file");
        // A missing archive would ordinarily give exit 3. The occupied output must take precedence.
        call(2, "rerio", "--archive", root.resolve("missing.tgz").toString(),
                "--research-use", "true", "--out", out.toString());
        assertEquals("retain this receipt", Files.readString(receipt));
        assertEquals("retain this file", Files.readString(model));
        assertFalse(Files.exists(out.resolve("WARNINGS.md")));
        assertFalse(Files.exists(out.resolve("analysis-status.json")));
    }
}
