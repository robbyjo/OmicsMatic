/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;

import static org.junit.jupiter.api.Assertions.*;

class PlinkLdPanelsTest {
    private static final String HITS = "trait chr pos id p\n";
    private static final String TWO = HITS + "X 1 1000 a 1e-13\nX 1 1001000 b 1e-9\n";
    private static final String BIM = "1 a 0 1000 A G\n1 b 0 1001000 C T\n1 c 0 5001000 G T\n";
    private static final String MANIFEST = "panel bfile keep pairs\n";
    private static final String FIRST = "first ref/one NA one.tsv\n";
    private static final String SECOND = "second ref/two NA two.tsv\n";
    private static final String HEADER = "SNP_A SNP_B HAP_R2\n";

    @TempDir Path tmp;
    private Path panels;
    private int counter;

    private static void tsv(Path path, String text) throws IOException {
        Files.writeString(path, text.replace(' ', '\t'));
    }

    @BeforeEach void references() throws IOException {
        panels = Files.createDirectory(tmp.resolve("panels"));
        Path ref = Files.createDirectory(panels.resolve("ref"));
        // Only BIM metadata and precomputed LD are available, no BED or FAM.
        Files.writeString(ref.resolve("one.bim"), BIM);
        Files.writeString(ref.resolve("two.bim"), BIM);
        tsv(panels.resolve("panels.tsv"), MANIFEST + FIRST + SECOND);
        pairs("a b 0.01\n", "b a 0.08\n");
    }

    private void pairs(String first, String second) throws IOException {
        tsv(panels.resolve("one.tsv"), HEADER + first);
        tsv(panels.resolve("two.tsv"), HEADER + second);
    }

    private Path run(int expected, String hits, String scope, String cutoffs) throws IOException {
        Path input = tmp.resolve("hits.tsv"), dest = tmp.resolve("out" + ++counter);
        tsv(input, hits);
        String[] args = {"leads", "--input", input.toString(), "--scope", scope,
                "--genome-build", "GRCh37", "--ld-panels", panels.resolve("panels.tsv").toString(),
                "--kb", "5000", "--r2-list", cutoffs, "--merge-bp", "1000000", "--gap", "lt",
                "--out", dest.toString()};
        var bytes = new ByteArrayOutputStream();
        try (var log = new PrintStream(bytes, true, StandardCharsets.UTF_8)) {
            assertEquals(expected, PlinkClumpCli.run(args, log, log), bytes::toString);
        }
        if (expected != 0) {
            assertTrue(bytes.toString().contains(expected == 3 ? "SKIP3" : "FAIL2"), bytes::toString);
            for (String name : List.of("membership.tsv","loci.tsv","ld-evidence.tsv"))
                assertFalse(Files.exists(dest.resolve(name)), name);
        }
        return dest;
    }

    private Path run(int expected) throws IOException {
        return run(expected, TWO, "trait", "0.05");
    }

    private static List<String> rows(Path dir, String file) throws IOException {
        return Files.readAllLines(dir.resolve(file + ".tsv")).stream()
                .skip(1).map(line -> line.replace('\t', ' ')).toList();
    }

    @Test void reversedPairInSecondPanelControlsAssignmentAndEvidence() throws IOException {
        var dir = run(0);
        assertEquals(List.of("0.05 X 1 X 1 1000 a 1e-13 1 X a 1.0 true",
                             "0.05 X 1 X 1 1001000 b 1e-9 2 X a 0.08 false"), rows(dir,"membership"));
        var evidence = rows(dir,"ld-evidence");
        assertEquals(2, evidence.size());
        assertTrue(evidence.contains("0.05 a b first 0.01 false false"));
        assertTrue(evidence.contains("0.05 a b second 0.08 true true"));
        tsv(panels.resolve("panels.tsv"), MANIFEST + SECOND + FIRST);
        var other = run(0);
        assertEquals(rows(dir,"membership"), rows(other,"membership"));
        assertEquals(new HashSet<>(evidence), new HashSet<>(rows(other,"ld-evidence")));
    }

    @Test void exactLdWindowAndMergeDistancesAreExclusiveAndCutoffsStartFresh() throws IOException {
        pairs("a b 0.05\na c 1\nb c 0.12\n", "c b 0.1\nb a 0.04\nc a 1\n");
        var dir = run(0, TWO + "X 1 5001000 c 1e-8\n", "trait", "0.05,0.03");
        // A and B are exactly 1 Mb apart. A and C are exactly 5 Mb apart.
        // At 0.05 B is independent of A and takes C. At 0.03 A takes B and C remains free.
        var members = rows(dir,"membership");
        assertEquals(6, members.size());
        assertTrue(members.contains("0.05 X 2 X 1 1001000 b 1e-9 2 X b 1.0 true"));
        assertTrue(members.contains("0.05 X 2 X 1 5001000 c 1e-8 3 X b 0.12 false"));
        assertTrue(members.stream().anyMatch(s -> s.startsWith("0.03 X ") && s.endsWith(" X a 0.05 false")));
        assertTrue(members.stream().anyMatch(s -> s.startsWith("0.03 X ") && s.endsWith(" X c 1.0 true")));
        assertEquals(4, rows(dir,"loci").size());
        var evidence = rows(dir,"ld-evidence");
        assertTrue(evidence.contains("0.05 a b first 0.05 false true"));
        assertTrue(evidence.contains("0.03 a b first 0.05 true true"));
        assertFalse(evidence.stream().anyMatch(s -> s.contains(" a c ")));
    }

    @Test void sharedIdsAreAssignedPerTraitOrPooledOncePerAssociation() throws IOException {
        var hits = TWO + "Y 1 1000 a 1e-9\nY 1 1001000 b 1e-14\n";
        var separate = run(0, hits, "trait", "0.05");
        var members = rows(separate,"membership");
        assertEquals(4, members.size());
        assertEquals(2, rows(separate,"loci").size());
        assertTrue(members.stream().anyMatch(s -> s.endsWith(" X a 0.08 false")));
        assertTrue(members.stream().anyMatch(s -> s.endsWith(" Y b 0.08 false")));
        var pooled = run(0, hits, "pooled", "0.05");
        var both = rows(pooled,"membership");
        assertEquals(4, both.size());
        assertEquals(2, both.stream().filter(s -> s.endsWith(" Y b 0.08 false")).count());
        assertEquals(1, both.stream().filter(s -> s.endsWith(" true")).count());
        assertEquals(1, rows(pooled,"loci").size());
    }

    @Test void explicitUnavailableLdIsNotAnAbsentComparisonOrAZero() throws IOException {
        pairs("a b NA\n", "b a 0.21\n");
        var dir = run(0);
        assertTrue(rows(dir,"membership").get(1).endsWith(" X a 0.21 false"));
        assertTrue(rows(dir,"ld-evidence").stream().anyMatch(s -> s.contains(" first NA ")));
        assertFalse(Files.readString(dir.resolve("WARNINGS.md")).isBlank());
        pairs("a b NA\n", "b a NA\n");
        var unresolved = run(0);
        assertEquals(2, rows(unresolved,"loci").size());
        assertEquals(2, rows(unresolved,"ld-evidence").stream().filter(s -> s.contains(" NA ")).count());
    }

    @Test void aPassingPanelDoesNotHideAMissingComparisonInAnotherPanel() throws IOException {
        pairs("a b 0.99\n", "b c 0.01\n");
        run(2);
    }

    @ParameterizedTest @ValueSource(strings={"1 b 0 1001001 C T", "2 b 0 1001000 C T"})
    void secondPanelMustMatchCoordinates(String changed) throws IOException {
        Files.writeString(panels.resolve("ref/two.bim"), "1 a 0 1000 A G\n" + changed + "\n");
        run(2);
    }

    @ParameterizedTest @ValueSource(strings={"one.tsv","ref/two.bim","panels.tsv"})
    void unavailableInputsSkipTheEntireComparison(String path) throws IOException {
        Files.delete(panels.resolve(path));
        run(3);
    }

    @ParameterizedTest @ValueSource(strings={"a b NaN", "a b Infinity", "a b 1.0001", "a b -0.01",
            "a b broken", "a b 0.3\nb a 0.2", "a b", "a b 0.8 extra"})
    void invalidPairsCannotPublishMembership(String bad) throws IOException {
        pairs("a b 0.3\n", bad + "\n");
        run(2);
    }

    @Test void incorrectPairColumnOrRepeatedPanelFails() throws IOException {
        tsv(panels.resolve("one.tsv"), "SNP_A SNP_B R2\na b 0.8\n");
        run(2);
        pairs("a b 0.3\n", "b a 0.4\n");
        tsv(panels.resolve("panels.tsv"), MANIFEST + FIRST + SECOND.replace("second", "first"));
        run(2);
    }
}
