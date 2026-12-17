/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;

class LongReadQcHifiTest {
    @TempDir Path dir;
    private Path input, blast, blocklist, filtered, stats, decisions;
    private static final String HEADER = "input_row\tread_id\toriginal_length\tretained_length\toutput_records\tstatus\n";
    private static final String A = record("unit.1"), B = record("unit.10"), C = record("unit.32");

    private static String record(String token) {
        return "@" + token + " note\n" + "A".repeat(50) + "\n+\n" + "I".repeat(50) + "\n";
    }

    private static String hit(String token, String subject, int length, String identity) {
        return token + "\t" + subject + "\t" + identity + "\t" + length + "\t0\t0\t1\t" + length
                + "\t" + length + "\t1\t2.0e-12\t72.1\n";
    }

    private static String summary(int n, int removed, String p1, String p2) {
        return "Started on test\nFor the reads dataset:\n"
                + "Removing reads containing adapters a minimum of 44 bp in length and 97% match.\n\n"
                + "Number of ccs reads: " + n + "\n"
                + "Number of adapter contaminated ccs reads: " + removed + " (" + p1 + "% of total)\n"
                + "Number of ccs reads retained: " + (n - removed) + " (" + p2 + "% of total)\n\nFinished on test\n";
    }

    private void gzip(String text) throws IOException {
        try (var out = new GZIPOutputStream(Files.newOutputStream(filtered))) {
            out.write(text.getBytes(StandardCharsets.US_ASCII));
        }
    }

    @BeforeEach void prepare() throws IOException {
        input = Files.writeString(dir.resolve("reads.fastq"), A + B + C);
        blast = Files.writeString(dir.resolve("reads.contaminant.blastout"),
                hit("unit.1", "gnl|uv|NGB00972.1:1-45", 44, "97.000"));
        blocklist = Files.writeString(dir.resolve("reads.blocklist"), "unit.1\n");
        stats = Files.writeString(dir.resolve("reads.stats"), summary(3, 1, "33.3333", "66.6667"));
        filtered = dir.resolve("reads.filt.fastq.gz");
        gzip(B + C);
        decisions = dir.resolve("decisions.tsv");
    }

    private long audit() throws IOException {
        return LongReadQcHifi.audit(input, dir, decisions);
    }

    private void rejected() throws IOException {
        assertThrows(IOException.class, this::audit);
        assertFalse(Files.exists(decisions));
        try (var files = Files.list(dir)) {
            assertFalse(files.anyMatch(p -> p.getFileName().toString().startsWith(".hifi-")));
        }
    }

    @Test void exactTokensOrderAndLengths() throws IOException {
        assertEquals(2, audit());
        assertEquals(HEADER + "1\tunit.1\t50\t0\t0\tremoved\n2\tunit.10\t50\t50\t1\tretained\n"
                + "3\tunit.32\t50\t50\t1\tretained\n", Files.readString(decisions));
    }

    @Test void bothCutoffsAndRepeatedHitsAreReconciled() throws IOException {
        Files.writeString(blast, hit("unit.1", "NGB00972", 44, "97")
                + hit("unit.1", "NGB00972", 40, "100")
                + hit("unit.10", "NGB00972", 43, "100")
                + hit("unit.10", "NGB00973", 33, "100")
                + hit("unit.10", "NGB00973", 34, "96.999")
                + hit("unit.32", "gnl|uv|NGB00973.1:1-35", 34, "97.0"));
        Files.writeString(blocklist, "unit.1\nunit.32\n");
        gzip(B);
        Files.writeString(stats, summary(3, 2, "66.6667", "33.3333"));
        assertEquals(1, audit());
        assertTrue(Files.readString(decisions).contains("2\tunit.10\t50\t50\t1\tretained\n"));
    }

    @Test void noHitsRetainAll() throws IOException {
        Files.writeString(blast, "");
        Files.writeString(blocklist, "");
        Files.writeString(stats, summary(3, 0, "0", "100"));
        gzip(A + B + C);
        assertEquals(3, audit());
    }

    @Test void everyReadFilteredProducesDecisionsAndCompleteEmptyGzip() throws IOException {
        Files.writeString(input, A);
        Files.writeString(stats, summary(1, 1, "100", "0"));
        gzip("");
        assertEquals(0, audit());
        assertEquals(HEADER + "1\tunit.1\t50\t0\t0\tremoved\n", Files.readString(decisions));
    }

    @Test void substringOverRemovalRejectedDespiteConsistentUpstreamTotals() throws IOException {
        gzip(C); // Fixed-string grep excluded unit.10 as well as unit.1.
        var error = assertThrows(IOException.class, this::audit);
        assertTrue(error.getMessage().contains("substring"));
        assertFalse(Files.exists(decisions));
    }

    @ParameterizedTest
    @ValueSource(strings = {"sequence", "quality", "header", "plus", "reordered", "extra", "unterminated"})
    void retainedRecordsMustMatchEveryField(String changed) throws IOException {
        String data = switch (changed) {
            case "sequence" -> B.replaceFirst("AAA", "CAA") + C;
            case "quality" -> B.replaceFirst("III", "IIJ") + C;
            case "header" -> B.replace("note", "changed") + C;
            case "plus" -> B.replace("+", "+unit.10") + C;
            case "reordered" -> C + B;
            case "extra" -> B + C + A;
            default -> B + C.stripTrailing();
        };
        gzip(data);
        rejected();
    }

    @ParameterizedTest
    @ValueSource(strings = {"reads.blocklist", "reads.stats", "reads.contaminant.blastout", "reads.filt.fastq.gz"})
    void missingFileIsAnError(String name) throws IOException {
        Files.delete(dir.resolve(name));
        rejected();
    }

    @ParameterizedTest
    @ValueSource(strings = {"", "unit.1\nunit.1\n", "unit.10\n", "unit.1\nother\n", "unit.1 note\n"})
    void blocklistMustMatchExactly(String value) throws IOException {
        Files.writeString(blocklist, value);
        rejected();
    }

    @ParameterizedTest
    @ValueSource(strings = {"short", "nan", "id", "coordinates", "missing-query", "bad-evalue"})
    void malformedOrUnknownBlastHit(String defect) throws IOException {
        String original = Files.readString(blast);
        Files.writeString(blast, switch (defect) {
            case "short" -> original + "truncated\trow\n";
            case "nan" -> original.replace("97.000", "NaN");
            case "id" -> original.replace("NGB00972", "unknown");
            case "coordinates" -> original.replace("\t1\t44\t44\t1\t", "\t9\t52\t44\t1\t");
            case "missing-query" -> original + hit("absent", "NGB00972", 25, "100");
            default -> original.replace("2.0e-12", "-1");
        });
        rejected();
    }

    @ParameterizedTest
    @ValueSource(strings = {"total", "retained", "percentage", "settings", "incomplete"})
    void disagreeingStats(String defect) throws IOException {
        String original = Files.readString(stats);
        Files.writeString(stats, switch (defect) {
            case "total" -> original.replace("reads: 3", "reads: 4");
            case "retained" -> original.replace("retained: 2", "retained: 1");
            case "percentage" -> original.replace("66.6667", "66.6666");
            case "settings" -> original.replace("44 bp", "45 bp");
            default -> original.substring(0, original.indexOf("Finished"));
        });
        rejected();
    }

    @Test void percentagesUseUpstreamRoundedComplement() throws IOException {
        StringBuilder all = new StringBuilder(), hits = new StringBuilder(), ids = new StringBuilder();
        for (int i = 1; i <= 12; i++) {
            String token = "case" + i;
            all.append(record(token));
            if (i < 12) {
                hits.append(hit(token, "NGB00972", 44, "100"));
                ids.append(token).append('\n');
            }
        }
        Files.writeString(input, all);
        Files.writeString(blast, hits);
        Files.writeString(blocklist, ids);
        Files.writeString(stats, summary(12, 11, "91.6667", "8.3333"));
        gzip(record("case12"));
        assertEquals(1, audit());
    }

    @Test void rejectUncompressedImpostor() throws IOException {
        Files.writeString(filtered, B + C);
        rejected();
    }

    @Test void rejectTruncatedGzip() throws IOException {
        byte[] bytes = Files.readAllBytes(filtered);
        Files.write(filtered, Arrays.copyOf(bytes, bytes.length - 3));
        rejected();
    }

    @Test void existingDecisionFileSurvives() throws IOException {
        Files.writeString(decisions, "existing");
        assertThrows(IOException.class, this::audit);
        assertEquals("existing", Files.readString(decisions));
    }
}
