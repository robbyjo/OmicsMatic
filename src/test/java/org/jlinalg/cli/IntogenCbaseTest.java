/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.*;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class IntogenCbaseTest {
    @TempDir Path root;
    private Path cohort, vep, fasta, out;
    private static final String TABLE = "Gene\tmut_eff\tmut_nuc\tcontext\nABC\tmissense\tC\t0\n";

    @BeforeEach void setup() throws IOException {
        cohort = Files.writeString(root.resolve("input.tsv"), TABLE);
        vep = Files.writeString(root.resolve("vep.tsv"), "#Uploaded_variation\tLocation\tSYMBOL\tConsequence\n"
                + "s__v__A__C__2\t1:2\tABC\tmissense_variant\n");
        fasta = Files.writeString(root.resolve("ref.fa"), ">1\nAAA\n");
        out = root.resolve("run");
    }

    private void invoke(int code, String... args) throws IOException {
        var command = new ArrayList<>(List.of(args));
        command.addAll(List.of("--out", out.toString()));
        var bytes = new ByteArrayOutputStream();
        try (var log = new PrintStream(bytes)) {
            assertEquals(code,IntogenCli.run(command.toArray(String[]::new),log,log),bytes::toString);
        }
        assertTrue(Files.readString(out.resolve("analysis-status.json")).contains("\"exit_code\":" + code));
        assertFalse(Files.exists(out.resolve("work")));
        assertFalse(Files.exists(out.resolve("products")));
        if (code != 0) {
            assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(code == 3 ? "SKIP3" : "FAIL2"));
            for (String f : List.of("cohort.tsv","cbase.tsv.gz","runtime.tsv","simulations.tsv"))
                assertFalse(Files.exists(out.resolve(f)));
        }
    }

    @Test void packagedSourceHasPinnedDigest() throws IOException {
        var source = root.resolve("source.py");
        IntogenCbase.unpack(source);
        assertEquals("4d7488f44390a89834187131a6d1b55a9bd9685304f8c161ef98df93bbc5a2fa",
                FollowupSupport.hash(source));
    }

    @Test void independentPreparationNeedsNoPython() throws IOException {
        invoke(0,"cbase-prepare","--vep",vep.toString(),"--reference",fasta.toString());
        assertEquals(TABLE, Files.readString(out.resolve("cohort.tsv")).replace("\r\n","\n"));
        String metadata = Files.readString(out.resolve("manifest.yaml"));
        assertTrue(metadata.contains(FollowupSupport.hash(vep)) && metadata.contains(FollowupSupport.hash(fasta)));
    }

    @Test void requiresOneInputMode() throws IOException {
        invoke(2,"cbase-original","--vep",vep.toString(),"--reference",fasta.toString(),
                "--mutations",cohort.toString());
    }

    @Test void skipsMissingRuntime() throws IOException {
        invoke(3,"cbase-original","--mutations",cohort.toString(),"--seed","17",
                "--python",root.resolve("absent").toString(),"--datasets",root.toString());
    }

    @Test void skipsIncompleteDatasetBeforeExecuting() throws IOException {
        invoke(3,"cbase-original","--mutations",cohort.toString(),"--seed","17",
                "--python",cohort.toString(),"--datasets",root.toString());
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("quintuplets.txt"));
    }

    @Test void rejectsInvalidSeed() throws IOException {
        invoke(2,"cbase-original","--mutations",cohort.toString(),"--seed","4294967296");
    }

    @Test void rejectsInvalidCohortBeforeCheckingRuntime() throws IOException {
        Files.writeString(cohort,TABLE+"ABC\tnonsense\tA\t0\n");
        invoke(2,"cbase-original","--mutations",cohort.toString(),"--seed","17");
    }
}
