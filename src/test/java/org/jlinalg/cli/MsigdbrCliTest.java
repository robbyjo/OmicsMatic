package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class MsigdbrCliTest {
    @TempDir Path dir;
    private final ByteArrayOutputStream error = new ByteArrayOutputStream();

    private int run(String... args) { return MsigdbrCli.run(args, System.out, new PrintStream(error)); }

    @Test void skipMissingReferenceAndFailTamperedBundleWithoutPublishing() throws Exception {
        Path out = dir.resolve("result.tsv");
        String[] args = {"--bundle", dir.toString(), "--out", out.toString()};
        assertEquals(3, run(args));
        assertTrue(error.toString().contains("export_7_5_1.R"));
        for (String file : new String[]{"sets.tsv", "memberships.tsv", "genes.tsv", "bundle.properties"})
            Files.writeString(dir.resolve(file), "changed");
        assertEquals(2, run(args));
        assertFalse(Files.exists(out));
        try (var files = Files.list(dir)) { assertEquals(4, files.count()); }
    }

    @Test void preserveExistingOutputAndRejectOtherSpeciesOption() throws Exception {
        Path out = dir.resolve("existing.tsv");
        Files.writeString(out, "kept");
        assertEquals(2, run("--bundle", dir.toString(), "--out", out.toString()));
        assertEquals("kept", Files.readString(out));
        assertEquals(2, run("--species", "mouse"));
        assertEquals(0, run("--help"));
    }
}
