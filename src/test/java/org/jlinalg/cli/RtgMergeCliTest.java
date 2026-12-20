/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class RtgMergeCliTest {
    @TempDir Path dir;

    @Test void exactCommandAndExplicitOverrides() throws IOException {
        List<String> expected = List.of("vcfmerge", "-o", "merged.vcf.gz", "first.vcf.gz", "second.vcf.gz");
        assertEquals(expected, RtgMergeCli.command("default", null));
        for (var mode : Map.of("same-alt", "--no-merge-alts", "preserve", "--preserve-formats",
                "separate", "--no-merge-records").entrySet()) {
            List<String> forced = new ArrayList<>(expected);
            forced.addAll(1, List.of(mode.getValue(), "-f", "DP,AD,END"));
            assertEquals(forced, RtgMergeCli.command(mode.getKey(), "DP,AD,END"));
        }
        for (String value : List.of("", "DP,", "END,END", "DP, AD", ",END", "-F", "--force-merge-all", "x\n"))
            assertThrows(IOException.class, () -> RtgMergeCli.command("default", value));
        assertThrows(IOException.class, () -> RtgMergeCli.command("wrong", null));
    }

    private static RtgMergeQc.Stats sample(long size, String... names) {
        return new RtgMergeQc.Stats(List.of(names), 1, 1, 0, 0, 0, 0, 0, 0, Map.of("chr1", size));
    }

    @Test void enforcesAssemblyAndSamplePolicy() throws IOException {
        var a = sample(10, "a");
        var b = sample(10, "b");
        assertEquals(List.of("a"), RtgMergeCli.samples(a, a, "same"));
        assertEquals(List.of("b", "a"), RtgMergeCli.samples(b, a, "distinct"));
        assertThrows(IOException.class, () -> RtgMergeCli.samples(a, b, "same"));
        assertThrows(IOException.class, () -> RtgMergeCli.samples(a, a, "distinct"));
        assertThrows(IOException.class, () -> RtgMergeCli.samples(a, a, "auto"));
        assertThrows(IOException.class, () -> RtgMergeCli.samples(a, sample(11, "a"), "same"));
        assertThrows(IOException.class, () -> RtgMergeCli.samples(a, sample(10, "a", "b"), "distinct"));
    }

    private String run(int code, String... args) {
        ByteArrayOutputStream log = new ByteArrayOutputStream();
        PrintStream output = new PrintStream(log);
        assertEquals(code, RtgMergeCli.run(args, output, output), log::toString);
        return log.toString();
    }

    @Test void skipIsActionableAndNeverCreatesResults() throws IOException {
        var folder = dir.resolve("skip");
        var msg = run(3, "--out", folder.toString());
        assertTrue(msg.contains("SKIP3"));
        assertTrue(msg.contains("install_rtg.py"));
        assertTrue(Files.readString(folder.resolve("WARNINGS.md")).contains("prohibited"));
        assertTrue(Files.readString(folder.resolve("analysis-status.json")).contains("skipped"));
        assertFalse(Files.exists(folder.resolve("merged.vcf.gz")));
        assertTrue(run(2, "--out", folder.toString()).contains("FAIL2"));
        assertTrue(Files.readString(folder.resolve("analysis-status.json")).contains("skipped"));
    }

    @Test void unknownReleaseFailsBeforeExecution() throws IOException {
        Path first = Files.writeString(dir.resolve("one"), "A");
        Path second = Files.writeString(dir.resolve("two"), "B");
        Path jar = Files.writeString(dir.resolve("rtg"), "modified");
        Path folder = dir.resolve("failed");
        assertTrue(run(2, "--rtg-jar", jar.toString(), "--first", first.toString(), "--second", second.toString(),
                "--out", folder.toString()).contains("3.12.1"));
        assertTrue(Files.readString(folder.resolve("analysis-status.json")).contains("failed"));
        for (String name : List.of("rtg.log", "summary.tsv", "merged.vcf.gz", "collisions.tsv"))
            assertFalse(Files.exists(folder.resolve(name)));
    }

    @Test void rejectsUnsupportedArguments() {
        assertTrue(run(0, "--help").contains("Order matters"));
        assertTrue(run(2, "--first", "a", "--first", "b").contains("FAIL2"));
        assertTrue(run(2, "--force-merge-all", "true").contains("FAIL2"));
    }
}
