/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class IntogenMutPanningTest {
    @TempDir Path root;

    private Path check(int code, String... args) throws IOException {
        Path out = root.resolve("new-output");
        var options = new ArrayList<>(List.of("mutpanning-filter", "--raw", root.resolve("raw").toString(),
                "--filter-dir", root.toString(), "--out", out.toString()));
        options.addAll(List.of(args));
        var bytes = new ByteArrayOutputStream();
        try (var ps = new PrintStream(bytes)) {
            assertEquals(code, IntogenCli.run(options.toArray(String[]::new), ps, ps), bytes.toString());
        }
        assertTrue(Files.readString(out.resolve("analysis-status.json")).contains("\"exit_code\":" + code));
        if (code != 0) {
            assertTrue(bytes.toString().contains(code == 3 ? "SKIP3" : "FAIL2"));
            for (var name : List.of("masked.tsv", "mutpanning.tsv", "filter-audit.tsv", "products", "work"))
                assertFalse(Files.exists(out.resolve(name)));
        }
        return out;
    }

    private String setup() throws IOException {
        Files.writeString(root.resolve("raw"), "Name\tTargetSize\tTargetSizeSyn\tCount\tCountSyn\tSignificanceSyn\tFDRSyn\tSignificance\tFDR\n"
                + "A\t10\t3\t5\t1\t0.2\t0.25\t0.03\t0.04\n");
        Files.writeString(root.resolve("ApprovedSymbols.txt"), "Symbol\tB\tC\tOther\tMore\nA\tB\tC\tA1\tA2\n");
        Files.writeString(root.resolve("BlackList.txt"), "X\n");
        Files.writeString(root.resolve("census.csv"), "Name\nY\n");
        return Files.createFile(root.resolve("mask")).toString();
    }

    @Test void skipMissingReference() throws IOException {
        assertTrue(Files.readString(check(3).resolve("WARNINGS.md")).contains("ApprovedSymbols"));
    }

    @Test void skipAbsentAlignmentEvidence() throws IOException {
        setup();
        assertTrue(Files.readString(check(3).resolve("WARNINGS.md")).contains("--pslx"));
    }

    @Test void rejectContradictorySources() throws IOException {
        check(2, "--masked", setup(), "--uniform", "true");
    }

    @Test void hashSecondaryInputsAndDiscloseMaskProvenance() throws IOException {
        Path out = check(0, "--masked", setup());
        String manifest = Files.readString(out.resolve("manifest.yaml"));
        for (String file : List.of("raw", "mask", "ApprovedSymbols.txt", "BlackList.txt", "census.csv"))
            assertTrue(manifest.contains(FollowupSupport.hash(root.resolve(file))));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("No alignments were checked"));
        assertEquals(2, Files.readAllLines(out.resolve("mutpanning.tsv")).size());
    }
}
