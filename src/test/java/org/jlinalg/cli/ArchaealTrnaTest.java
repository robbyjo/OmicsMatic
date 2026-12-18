/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.Map;
import java.util.zip.GZIPOutputStream;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;

import static org.junit.jupiter.api.Assertions.*;

class ArchaealTrnaTest {
    @TempDir Path dir;
    private static final String GROUPS = "Sequence  \t\ttRNA   \tBounds \ttRNA\tAnti\tIntron Bounds\tInf\t      \n";
    private static final String COLUMNS = "Name      \ttRNA #\tBegin  \tEnd    \tType\tCodon\tBegin\tEnd\tScore\tNote\n";
    private static final String RULE = "--------  \t------\t-----  \t------ \t----\t-----\t-----\t----\t------\t------\n";
    private static final String HEADER = GROUPS + COLUMNS + RULE;
    private static final String ROW = "seq.1     \t1\t1      \t128    \tThr\tTGT\t0\t0\t76.20\t\n";
    private static final String REVERSE = "seq.2\t1\t600\t478\tIle2\tCAT\t565,515\t543,509\t51.7\tpseudo\n";
    private static final Map<String,Long> LENGTHS = Map.of("seq.1", 128L, "seq.2", 600L);
    private final List<String> warnings = new ArrayList<>();

    private List<ArchaealTrna.Hit> parse(String content) throws IOException {
        Path input = Files.writeString(dir.resolve("archaea.out"), content);
        return ArchaealTrna.parse(input, LENGTHS, warnings);
    }

    @Test void readsPaddedNamesAndInclusiveCoordinatesInOriginalOrder() throws IOException {
        var hits = parse(HEADER + ROW + REVERSE);
        assertEquals(List.of(
                new ArchaealTrna.Hit("seq.1", 1, 128, "+", "Thr", "TGT", "76.20", "", false),
                new ArchaealTrna.Hit("seq.2", 478, 600, "-", "Ile2", "CAT", "51.7", "pseudo", true)), hits);
        assertThrows(UnsupportedOperationException.class, hits::clear);
        assertTrue(warnings.stream().anyMatch(w -> w.contains("1 tRNAscan-SE pseudo")));
        assertTrue(warnings.stream().anyMatch(w -> w.contains("1 special")));
        assertFalse(warnings.stream().anyMatch(w -> w.contains("repeated")));
    }

    @Test void gzippedWindowsLinesAndMultipleIntrons() throws IOException {
        Path file = dir.resolve("arc.out.gz");
        String text = HEADER + ROW.replace("0\t0", "21,80\t42,85");
        try (var gzip = new GZIPOutputStream(Files.newOutputStream(file))) {
            gzip.write(text.replace("\n", "\r\n").getBytes(StandardCharsets.UTF_8));
        }
        var hits = ArchaealTrna.parse(file, LENGTHS, warnings);
        assertEquals(1, hits.size());
        assertEquals("76.20", hits.get(0).score());
        assertTrue(warnings.isEmpty());
    }

    @Test void readsTheFullCoordinateRangeWithoutNarrowing() throws IOException {
        Path file = Files.writeString(dir.resolve("big.out"),
                HEADER + "large\t11\t3000000001\t3000000081\tLeu\tCAA\t0\t0\t6.120e1\t\n");
        var hit = ArchaealTrna.parse(file, Map.of("large", 3000000081L), warnings).get(0);
        assertEquals(3000000001L, hit.start());
        assertEquals(3000000081L, hit.end());
        assertEquals("6.120e1", hit.score());
    }

    @Test void retainsEveryRowAndWarnsOnRepeatedIds() throws IOException {
        var hits = parse(HEADER + ROW + ROW + ROW.replace("\t1\t", "\t2\t"));
        assertEquals(3, hits.size());
        assertTrue(warnings.stream().anyMatch(w -> w.contains("1 repeated")));
    }

    @ParameterizedTest
    @ValueSource(strings = {"iMet", "fMet", "Ile2", "Sup", "SeC", "Undet"})
    void leavesSpecialIsotypesDistinctFromPseudogenes(String label) throws IOException {
        var hit = parse(HEADER + ROW.replace("Thr", label)).get(0);
        assertEquals(label, hit.type());
        assertFalse(hit.pseudo());
        assertTrue(warnings.stream().anyMatch(w -> w.contains("special")));
    }

    @ParameterizedTest
    @ValueSource(strings = {"NNN", "MRT", "???"})
    void preservesAmbiguity(String anticodon) throws IOException {
        var hit = parse(HEADER + ROW.replace("Thr", "Undet").replace("TGT", anticodon)).get(0);
        assertEquals(anticodon, hit.anticodon());
        assertTrue(warnings.stream().anyMatch(w -> w.contains("ambiguous")));
    }

    @ParameterizedTest
    @ValueSource(strings = {"", HEADER})
    void zeroCallsNeedIndependentConfirmation(String text) throws IOException {
        assertTrue(parse(text).isEmpty());
        assertTrue(warnings.stream().anyMatch(w -> w.contains("WARNING") && w.contains("no-hit log")));
    }

    @Test void requiresSourceContigsAndReadableResults() throws IOException {
        Path file = dir.resolve("missing.out");
        assertThrows(IOException.class, () -> ArchaealTrna.parse(file, LENGTHS, warnings));
        Files.writeString(file, HEADER);
        assertThrows(IOException.class, () -> ArchaealTrna.parse(file, Map.of(), warnings));
    }

    @Test void zeroRequiresEitherNoBytesOrTheWholeHeader() {
        for (String malformed : List.of("\n", GROUPS, GROUPS + COLUMNS, "No tRNAs found.\n",
                ROW, HEADER + "\n", HEADER + HEADER, HEADER.replace("tRNA #", "Count"),
                HEADER.replace("Anti", "   "), HEADER.replace("Inf", "Cove"),
                HEADER.replace("Score\tNote", "Score\tScore\tNote"), HEADER.replace("------", "----")))
            assertThrows(IOException.class, () -> parse(malformed), malformed);
        assertTrue(warnings.isEmpty());
    }

    @ParameterizedTest
    @ValueSource(strings = {
            "0=missing", "0=SEQ.1", "0= seq.1", "0=", "1=0", "1=2.0", "1=99999999999999999999",
            "2=0", "2=128", "2=-1", "3=129", "3=9223372036854775808", "3=1.0",
            "4=", "4=Invalid", "5=???", "5=TGAx", "5=TG", "5=UCA", "6=13", "7=19",
            "8=NaN", "8=Infinity", "8=0x10p1", "8=1e500", "8=20xyz", "8=",
            "9=notpseudo", "9=Pseudo", "9=IPD:-1.02"
    })
    void rejectsMalformedRowsWithLineContext(String change) {
        String[] fields = ROW.substring(0, ROW.length() - 1).split("\t", -1);
        String[] key = change.split("=", -1);
        fields[Integer.parseInt(key[0])] = key[1];
        IOException error = assertThrows(IOException.class,
                () -> parse(HEADER + REVERSE + String.join("\t", fields) + "\n"));
        assertTrue(error.getMessage().contains("line 5"));
        assertTrue(warnings.isEmpty());
    }

    @ParameterizedTest
    @ValueSource(strings = {"0\t12", "1\t5", "60\t128", "0,10\t0,13", "80\t65", "37,80\t50",
            "50\t55,70", "20,\t35,"})
    void rejectsMalformedPairedIntronLists(String introns) {
        assertThrows(IOException.class, () -> parse(HEADER + ROW.replace("0\t0", introns)));
    }

    @ParameterizedTest
    @ValueSource(strings = {"20,30\t30,40", "60,42\t75,85", "22,42\t55,47"})
    void retainsOverlappingIntronPredictionsWithWarning(String introns) throws IOException {
        assertEquals(1, parse(HEADER + ROW.replace("0\t0", introns)).size());
        assertTrue(warnings.stream().anyMatch(s -> s.contains("Overlapping introns")));
    }

    @Test void reverseIntronOverlapFromStudy() throws IOException {
        var input = Files.writeString(dir.resolve("study.tsv"), HEADER + "A\t1\t8288\t8201\tCys\tGCA\t8252,8250\t8249,8239\t51.6\t\n");
        var hits = ArchaealTrna.parse(input, Map.of("A", 9000L), warnings);
        assertEquals(1, hits.size());
        assertTrue(warnings.stream().anyMatch(s -> s.contains("Overlapping introns")));
    }

    @Test void rejectsForwardIntronOnReverseStrand() {
        assertThrows(IOException.class, () -> parse(HEADER + REVERSE.replace("565,515", "540,515")));
    }

    @Test void missingNoteOrExtraColumnsAreNotValidStandardRows() {
        assertThrows(IOException.class, () -> parse(HEADER + ROW.stripTrailing()));
        assertThrows(IOException.class, () -> parse(HEADER + ROW.stripTrailing() + "\t0\tpseudo\n"));
        assertThrows(IOException.class, () -> parse(HEADER + ROW.replace('\t', ' ')));
    }
}
