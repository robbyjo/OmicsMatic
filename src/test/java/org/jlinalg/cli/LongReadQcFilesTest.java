/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.FileAlreadyExistsException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.StandardOpenOption;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;

class LongReadQcFilesTest {
    @TempDir Path root;

    private static final String A = "@a  sample one\nACNGTT\n+a original\n!#I~J8\n";
    private static final String B = "@b\nTGCATG\n+\nABCDEF\n";
    private static final String HEADER = "input_row\tread_id\toriginal_length\tretained_length\toutput_records\tstatus\n";

    private Path file(String name, String content) throws IOException {
        return Files.writeString(root.resolve(name), content);
    }

    private Path gzip(String name, String content) throws IOException {
        Path out = root.resolve(name);
        try (var gzip = new GZIPOutputStream(Files.newOutputStream(out, StandardOpenOption.CREATE,
                StandardOpenOption.APPEND))) {
            gzip.write(content.getBytes(StandardCharsets.UTF_8));
        }
        return out;
    }

    private void noScratch() throws IOException {
        try (var files = Files.list(root)) {
            assertFalse(files.anyMatch(p -> p.getFileName().toString().startsWith(".read-qc-")));
        }
    }

    @Test void decompressesEveryMemberAndPreservesAllFields() throws IOException {
        Path source = gzip("input", A.replace("\n", "\r\n"));
        gzip("input", B);
        Path plain = root.resolve("plain");
        assertEquals(2, LongReadQcFiles.prepare(source, plain));
        assertEquals(A + B, Files.readString(plain));
        noScratch();
    }

    @Test void emptyPopulationAndHeaderOnlyAudit() throws IOException {
        Path plain = root.resolve("plain"), decisions = root.resolve("decisions");
        assertEquals(0, LongReadQcFiles.prepare(gzip("empty.gz", ""), plain));
        assertEquals(0, Files.size(plain));
        assertEquals(0, LongReadQcFiles.porechop(plain, file("trimmed", ""), decisions));
        assertEquals(HEADER, Files.readString(decisions));
    }

    @ParameterizedTest
    @ValueSource(strings = {
            "@a other\nTG\n+\nII\n", "@x\ttab\nT\n+\nI\n", "@x\nT\n+x\tother\nI\n",
            "@x\n\n+\n\n", "@x\nACGT\n+\nIII\n", "@x\nAc\n+\nII\n", "@x\nAU\n+\nII\n",
            "@x\nTG\n+\nI \n", "@x\nA\n+y\nI\n", "@x\nA\n+\nI", "@x\nTT\n+\n"
    })
    void rejectsInvalidOrDuplicateInputAfterValidPrefix(String bad) throws IOException {
        Path plain = root.resolve("plain");
        Path original = file("input", A + bad);
        assertThrows(IOException.class, () -> LongReadQcFiles.prepare(original, plain));
        assertFalse(Files.exists(plain));
        assertEquals(A + bad, Files.readString(original));
        noScratch();
    }

    @Test void rejectsBrokenGzipTailAfterOneValidMember() throws IOException {
        Path gzip = gzip("input.gz", A);
        Files.write(gzip, new byte[]{31, -117, 8}, StandardOpenOption.APPEND);
        Path plain = root.resolve("plain");
        assertThrows(IOException.class, () -> LongReadQcFiles.prepare(gzip, plain));
        assertFalse(Files.exists(plain));
        noScratch();
    }

    @Test void doesNotReplaceExistingOutputs() throws IOException {
        Path input = file("in", B), target = file("target", "mine");
        assertThrows(FileAlreadyExistsException.class, () -> LongReadQcFiles.prepare(input, target));
        assertThrows(FileAlreadyExistsException.class, () -> LongReadQcFiles.porechop(input, input, target));
        assertEquals("mine", Files.readString(target));
        noScratch();
    }

    @Test void preservesOrderedSplitMetadataAndRecordsAllDecisions() throws IOException {
        Path source = file("plain", A + B + "@c\nAC\n+\nIJ\n@d\nTN\n+\nJK\n");
        Path trimmed = file("result", "@a_1  sample one\nAC\n+\n!#\n@a_2  sample one\nGTT\n+\n~J8\n"
                + "@b\nGCA\n+\nBCD\n@d\nTN\n+\nJK\n");
        Path decisions = root.resolve("decisions");
        assertEquals(4, LongReadQcFiles.porechop(source, trimmed, decisions));
        assertEquals(HEADER + "1\ta\t6\t5\t2\tsplit\n2\tb\t6\t3\t1\ttrimmed\n"
                + "3\tc\t2\t0\t0\tremoved\n4\td\t2\t2\t1\tunchanged\n", Files.readString(decisions));
        noScratch();
    }

    @Test void splitWithOnlyOneSurvivingPieceStillCountsAsSplit() throws IOException {
        Path source = file("plain", B), part = gzip("part.gz", "@b_1\nTG\n+\nEF\n");
        Path decisions = root.resolve("decisions");
        assertEquals(1, LongReadQcFiles.porechop(source, part, decisions));
        assertEquals(HEADER + "1\tb\t6\t2\t1\tsplit\n", Files.readString(decisions));
    }

    @Test void repeatedBasesRequireQualityMatchAtTheSameOffset() throws IOException {
        Path source = file("in", "@r metadata  \nAAAAAAA\n+\n!!#!#~!\n");
        Path result = file("out", "@r metadata\nAAA\n+\n!#~\n");
        assertEquals(1, LongReadQcFiles.porechop(source, result, root.resolve("decisions")));
    }

    @ParameterizedTest
    @ValueSource(strings = {A, B, A + "@b\nGCA\n+\nBCD\n", A + "@b_1\nTGC\n+\nABC\n"})
    void rejectsAlteredReadsWhenNoAdaptersWereFound(String content) throws IOException {
        Path source = file("input", A + B), result = file("result", content), decisions = root.resolve("decisions");
        var failure = assertThrows(IOException.class,
                () -> LongReadQcFiles.porechop(source, result, decisions, true));
        assertTrue(failure.getMessage().contains("no adapters"));
        assertFalse(Files.exists(decisions));
        noScratch();
    }

    @Test void acceptsAllReadsWhenNoAdaptersWereFound() throws IOException {
        Path source = file("input", A + B), result = file("result", A + B);
        assertEquals(2, LongReadQcFiles.porechop(source, result, root.resolve("decisions"), true));
        noScratch();
    }

    @Test void allReadsRemovedIsValid() throws IOException {
        Path decisions = root.resolve("decisions");
        assertEquals(0, LongReadQcFiles.porechop(file("in", A + B), file("out", ""), decisions));
        assertEquals(HEADER + "1\ta\t6\t0\t0\tremoved\n2\tb\t6\t0\t0\tremoved\n", Files.readString(decisions));
    }

    @ParameterizedTest
    @ValueSource(strings = {
            "@x\nA\n+\nI\n", B + A, B + B, "@b\nAA\n+\nCD\n", "@b\nTG\n+\nCD\n", "@b\nTG\n+\nAB",
            "@b_2\nG\n+\nB\n", "@b_1\nTGC\n+\nABC\n@b_2\nCA\n+\nCD\n",
            "@b_1\nTG\n+\nEF\n@b_2\nTG\n+\nAB\n", "@b_1\nT\n+\nA\n@b_3\nG\n+\nF\n",
            "@a_1 sample one\nAC\n+\n!#\n", "@a  sample one_1\nAC\n+\n!#\n",
            "@a\nAC\n+\n!#\n", "@b\nTG\n+b\tunexpected\nAB\n"
    })
    void rejectsMalformedReorderedOrUnverifiedOutputs(String text) throws IOException {
        Path plain = file("plain", A + B), result = file("out", text), decisions = root.resolve("decisions");
        assertThrows(IOException.class, () -> LongReadQcFiles.porechop(plain, result, decisions));
        assertFalse(Files.exists(decisions));
        noScratch();
    }

    @Test void rejectsAmbiguousSplitNamesEvenWhenOriginalAppearsLater() throws IOException {
        Path plain = file("in", B + "@b_1\nTG\n+\nAB\n");
        Path result = file("out", "@b_1\nTG\n+\nAB\n"), decisions = root.resolve("decisions");
        IOException error = assertThrows(IOException.class, () -> LongReadQcFiles.porechop(plain, result, decisions));
        assertTrue(error.getMessage().contains("ambiguous"));
        assertFalse(Files.exists(decisions));
        noScratch();
    }
}
