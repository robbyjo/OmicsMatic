/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;
import static java.nio.charset.StandardCharsets.UTF_8;
import static org.junit.jupiter.api.Assertions.*;

class UkbTopHitsTest {
    private static final String HEADER = "trait\tchrom\tpos\tid\tp\n";
    private final List<String> warnings = new ArrayList<>();
    @TempDir Path dir;

    private long run(String rows) throws IOException {
        Path file = Files.writeString(dir.resolve("input.tsv"),HEADER + rows);
        return UkbTopHits.calculate(file,dir,warnings);
    }

    private List<String> records(String file) throws IOException {
        return Files.readAllLines(dir.resolve(file + ".tsv")).stream().skip(1).toList();
    }

    @Test void strictThresholdAndExactRanksBelowDoubleRange() throws IOException {
        assertEquals(1,run("trait\t1\t1\tboundary\t5e-8\n"
                + "trait\t1\t2\teligible\t4.999999999999999999999e-8\n"
                + "trait\t1\t3\tsecond\t1E-999\ntrait\t1\t4\tfirst\t1e-1000\n"));
        assertEquals(List.of("trait\t1\t4\tfirst\t1e-1000\t4\t4\t1\t3"),records("loci"));
        var decisions = records("decisions");
        assertEquals("trait\t1\t1\tboundary\t5e-8\tnot_significant\t\t\t\t\t\t",decisions.get(0));
        assertEquals("trait\t1\t2\teligible\t4.999999999999999999999e-8\tsuppressed\t4\tfirst\t1e-1000\t4\tfirst\t1e-1000",
                decisions.get(1));
        assertTrue(decisions.get(3).endsWith("\ttop_hit\t4\tfirst\t1e-1000\t4\tfirst\t1e-1000"));
        assertTrue(warnings.isEmpty());
    }

    @Test void mergeTransitiveChainThenKeepNextComponentDistinct() throws IOException {
        assertEquals(2,run("T\tX\t4000002\td\t1e-10\n"
                + "T\tX\t3000001\tc\t1e-20\nT\tX\t2000001\tb\t1e-30\nT\tX\t1000001\ta\t1e-10\n"
                + "T\tX\t1500001\tmiddle\t3e-9\nT\tX\t500001\tleft\t4e-8\n"
                + "T\tX\t3500001\tright\t2e-9\n"));
        assertEquals(List.of("T\tX\t2000001\tb\t1e-30\t1000001\t3000001\t3\t6",
                "T\tX\t4000002\td\t1e-10\t4000002\t4000002\t1\t1"),records("loci"));
        var decisions = records("decisions");
        assertTrue(decisions.get(1).endsWith("\tmerged_lead\t3000001\tc\t1e-20\t2000001\tb\t1e-30"));
        assertTrue(decisions.get(4).endsWith("\tsuppressed\t2000001\tb\t1e-30\t2000001\tb\t1e-30"));
        assertTrue(decisions.get(5).endsWith("\tsuppressed\t1000001\ta\t1e-10\t2000001\tb\t1e-30"));
        assertTrue(decisions.get(6).endsWith("\tsuppressed\t3000001\tc\t1e-20\t2000001\tb\t1e-30"));
        assertEquals(List.of("input_rows\t7","groups\t1","significant\t7","not_significant\t0",
                "leads\t4","suppressed\t3","merged_leads\t2","loci\t2","tied_p_groups\t1",
                "tied_p_rows\t2","zero_p\t0"),records("summary"));
    }

    @Test void suppressionDoesNotPropagateAndFirstCoveringLeadWinsOverNearest() throws IOException {
        assertEquals(1,run("T\t2\t1\tA\t1e-15\nT\t2\t500001\tB\t2e-14\nT\t2\t500002\tC\t3e-14\n"
                + "T\t2\t500000\tD\t4e-14\n"));
        assertEquals(List.of("T\t2\t1\tA\t1e-15\t1\t500002\t2\t4"),records("loci"));
        assertTrue(records("decisions").get(3).endsWith("\tsuppressed\t1\tA\t1e-15\t1\tA\t1e-15"));
    }

    @Test void tiesUsePositionThenIdAcrossEquivalentSpellings() throws IOException {
        assertEquals(1,run("T\t2\t900000\ta\t0.000E-100\nT\t2\t9\tz\t0\nT\t2\t009\tZ\t0.0\n"
                + "T\t2\t15\tother\t1e-999\n"));
        assertEquals(List.of("T\t2\t9\tZ\t0.0\t9\t900000\t2\t4"),records("loci"));
        assertTrue(records("decisions").get(2).startsWith("T\t2\t009\tZ\t0.0\ttop_hit\t9\tZ\t"));
        assertTrue(records("summary").containsAll(List.of("tied_p_groups\t1","tied_p_rows\t3","zero_p\t3")));
        assertTrue(warnings.stream().anyMatch(s -> s.contains("tied")));
        assertTrue(warnings.stream().anyMatch(s -> s.contains("p=0")));
    }

    @Test void interleavedGroupsUseIndependentWindowsAndStableOrderInGzip() throws IOException {
        String text = HEADER + "T\tX\t1\tA\t1\nT\t1\t1\tA\t1e-9\nU\t1\t1\tA\t1e-9\n"
                + "T\tY\t1\tA\t1\nT\tX\t4294967296\tA\t1e-9\nT\tX\t9223372036854775807\tA\t2e-9\n";
        Path input = dir.resolve("data.tsv.gz");
        try (var stream = new GZIPOutputStream(Files.newOutputStream(input))) { stream.write(text.getBytes(UTF_8)); }
        assertEquals(4,UkbTopHits.calculate(input,dir,warnings));
        assertEquals(List.of("T\tX\t4294967296\tA\t1e-9\t4294967296\t4294967296\t1\t1",
                "T\tX\t9223372036854775807\tA\t2e-9\t9223372036854775807\t9223372036854775807\t1\t1",
                "T\t1\t1\tA\t1e-9\t1\t1\t1\t1","U\t1\t1\tA\t1e-9\t1\t1\t1\t1"),records("loci"));
        assertEquals(6,records("decisions").size());
        assertTrue(records("summary").contains("groups\t4"));
        assertTrue(warnings.isEmpty());
    }

    @ParameterizedTest
    @ValueSource(strings={"","T\tX\t1\tA\t1.0\nT\tX\t2\tB\t1.0\n"})
    void headerOnlyOrNoSignificantResult(String text) throws IOException {
        assertEquals(0,run(text));
        assertEquals(1,warnings.size());
        assertTrue(warnings.get(0).contains("NO_RESULT"));
        assertTrue(records("loci").isEmpty());
        assertEquals(text.lines().count(),records("decisions").size());
        assertTrue(records("summary").containsAll(List.of("tied_p_rows\t0","loci\t0","leads\t0")));
    }

    @ParameterizedTest
    @ValueSource(strings={"", "NaN", "-1E-500", "0x1p-1", "1.000000000000000001", "1e", " 0", "Inf", "2e99"})
    void invalidP(String p) {
        assertThrows(IOException.class, () -> run("T\tX\t1\tA\t" + p + "\n"));
    }

    @ParameterizedTest
    @ValueSource(strings={"", "0", "-1", "1.0", "1E3", "9223372036854775808"})
    void invalidPosition(String pos) {
        assertThrows(IOException.class, () -> run("T\tX\t" + pos + "\tA\t1\n"));
    }

    @ParameterizedTest
    @ValueSource(strings={"T\t\t1\tA\t0", "T\t1\t1\t\t0", " \t1\t1\tA\t0", "T\t1\t1\tA \t0",
            "T\t1\t1\tA\t0\textra", "T\t1\t1\tA", ""})
    void malformedRow(String row) {
        assertThrows(IOException.class, () -> run(row + "\n"));
    }

    @Test void rejectWrongHeader() throws IOException {
        Path path = Files.writeString(dir.resolve("bad.tsv"),"trait\tchrom\tpos\tid\tP\n");
        assertThrows(IOException.class, () -> UkbTopHits.calculate(path,dir,warnings));
    }

    @ParameterizedTest
    @ValueSource(strings={"1","1e-8"})
    void duplicateKeysAcrossUnsortedBlocks(String p) {
        IOException e = assertThrows(IOException.class, () -> run("T\t2\t1\tA\t" + p + "\nT\t2\t2\tB\t.4\n"
                + "U\t2\t1\tA\t.1\nT\t2\t001\tA\t1\n"));
        assertTrue(e.getMessage().contains("Duplicate"));
    }
}
