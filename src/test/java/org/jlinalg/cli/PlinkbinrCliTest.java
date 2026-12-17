/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

final class PlinkbinrCliTest {
    @TempDir Path dir;
    private final ByteArrayOutputStream messages = new ByteArrayOutputStream();

    private int run(String... args) {
        var stream = new PrintStream(messages);
        return PlinkbinrCli.run(args, stream, stream);
    }

    private Path locate(int code) throws Exception {
        Path output = dir.resolve("result");
        assertEquals(code, run("locate", "--library", dir.toString(), "--out", output.toString()),
                messages.toString());
        assertTrue(Files.readString(output.resolve("analysis-status.json")).contains("\"exit_code\":" + code));
        if (code != 0) {
            String tag = code == 3 ? "SKIP3" : "FAIL2";
            assertTrue(messages.toString().contains(tag));
            assertTrue(Files.readString(output.resolve("WARNINGS.md")).contains(tag));
            assertFalse(Files.exists(output.resolve("plink.tsv")));
        }
        return output;
    }

    private Path create(String description) throws Exception {
        Path pkg = dir.resolve("plinkbinr");
        Files.createDirectories(pkg.resolve("bin"));
        Files.writeString(pkg.resolve("DESCRIPTION"), description);
        return pkg.resolve("bin").resolve(PlinkbinrCli.binaryName(PlinkbinrCli.platform(System.getProperty("os.name"))));
    }

    private static final String DESC = "Package: plinkbinr\nVersion: 0.0.0.9000\n";

    @Test void matchesSysnameAndSuffix() throws Exception {
        assertEquals("plink_Windows.exe", PlinkbinrCli.binaryName(PlinkbinrCli.platform("Windows 11")));
        assertEquals("plink_Darwin", PlinkbinrCli.binaryName(PlinkbinrCli.platform("Mac OS X")));
        assertEquals("Darwin", PlinkbinrCli.platform("Darwin"));
        assertEquals("plink_Linux", PlinkbinrCli.binaryName(PlinkbinrCli.platform("Linux")));
        assertThrows(VariantScoreAnalysis.Unavailable.class, () -> PlinkbinrCli.platform("FreeBSD"));
    }

    @Test void reportsUnverifiedFileWithoutExecutingIt() throws Exception {
        Path binary = Files.writeString(create(DESC), "abc");
        Path output = locate(0);
        var table = Files.readAllLines(output.resolve("plink.tsv"));
        assertEquals(2, table.size());
        String[] fields = table.get(1).split("\t");
        assertEquals("0.0.0.9000", fields[1]);
        assertEquals(binary.toRealPath(), Path.of(fields[2]));
        assertEquals("ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad", fields[3]);
        assertEquals("false", fields[4]);
        assertTrue(Files.readString(output.resolve("WARNINGS.md")).contains("Verify the installation"));
        assertEquals("abc", Files.readString(binary));
    }

    @Test void absentPackageSkips() throws Exception {
        locate(3);
        assertTrue(messages.toString().contains("--library"));
    }

    @Test void missingHostBinarySkips() throws Exception {
        Files.writeString(create(DESC).resolveSibling("plink"), "unrelated");
        locate(3);
    }

    @Test void emptyBinaryFails() throws Exception {
        Files.createFile(create(DESC));
        locate(2);
    }

    @Test void refusesOtherPackage() throws Exception {
        Files.writeString(create("Package: different\nVersion: 1\n"), "abc");
        locate(2);
    }

    @Test void rejectsAmbiguousVersion() throws Exception {
        create(DESC + "Version: 0.1\n");
        locate(2);
    }

    @Test void existingResultIsPreserved() throws Exception {
        Path sentinel = Files.writeString(dir.resolve("sentinel"), "keep");
        assertEquals(2, run("locate", "--library", dir.toString(), "--out", dir.toString()));
        assertEquals("keep", Files.readString(sentinel));
        assertFalse(Files.exists(dir.resolve("analysis-status.json")));
    }

    @Test void helpAndUsageErrors() {
        assertEquals(0, run("--help"));
        assertTrue(messages.toString().contains("plinkbinr locate"));
        assertEquals(2, run("run"));
        assertEquals(2, run("locate", "--library", "x", "--library", "y"));
        assertEquals(2, run("locate", "--bogus", "x"));
    }
}
