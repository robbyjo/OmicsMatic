/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.FileAlreadyExistsException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.List;
import java.util.zip.GZIPOutputStream;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;

import static org.junit.jupiter.api.Assertions.*;

class T1kEvaluationTest {
    private static final String INPUT = "gene\tsample\tbase\tpred\tqual\taccuracy\tbase_length\tavail\n";
    private static final String HEADER = "region\trows\tfull_match\tcorrect_protein\tdeletion_found"
            + "\textra_copy\tmissing_copy\tincorrect_protein\tunavailable_protein"
            + "\tprotein_or_deletion\tadjusted_denominator";
    private static final String HLA = "HLA-A\tPrivate1\t01:02:03:04\t01:02:03:04\t60\t4\t4\tNA\n";

    @TempDir Path tmp;

    private Path output() { return tmp.resolve("summary.tsv"); }

    private Path gzip(String data) throws IOException {
        Path file = tmp.resolve("t1k.csv.gz");
        try (var out = new GZIPOutputStream(Files.newOutputStream(file))) {
            out.write(data.getBytes(StandardCharsets.UTF_8));
        }
        return file;
    }

    private T1kEvaluation.Stats summarize(String rows) throws IOException {
        return T1kEvaluation.summarize(Files.writeString(tmp.resolve("data.tsv"), INPUT + rows), output());
    }

    @Test void publishedIntersectionUsesInputPresenceAndKeepsAllCopies() throws IOException {
        // The paper's figure reads identifier lists. Recover the comparable pairs from the released
        // table by excluding only absent input sides. Within-pair allele absences still count.
        String rows = "KIR2DL4\tPrivate1\t0010101\t0010101\t30\t3\t3\tNA\n"
                + HLA + HLA
                + "KIR2DL4\tPrivate1\t<MISSING>\t<MISSING>\t-1\t4\t4\tNA\n"
                + "KIR2DL4\tPrivate1\t0020101\t<MISSING>\t0\t0\tnan\tNA\n"
                + "HLA-A\tPrivate1\t01:02:03:04\t01:02:07\t0\t2\t4\tNA\n"
                + "HLA-DRB2\tPrivate1\t<MISSING>\t<INPUT_MISSING>\t0\t0\tnan\tNA\n"
                + "HLA-B\tPrivate2\t<INPUT_MISSING>\t05:01\t60\t0\tnan\tNA\n"
                + "HLA-B\tPrivate3\t<HAPLOID>\t<INPUT_MISSING>\t0\t0\tnan\tNA\n";
        var stats = T1kEvaluation.summarize(gzip((INPUT + rows).replace("\n", "\r\n")), output());
        assertEquals(new T1kEvaluation.Stats(9,6,1,2,3,3,2,2,true), stats);
        assertEquals(List.of(HEADER, "MHC\t3\t2\t3\t0\t0\t0\t0\t0\t3\t3",
                "KIR\t3\t2\t1\t1\t0\t1\t0\t0\t2\t2"), Files.readAllLines(output()));
    }

    @Test void classificationPrecedenceAndAdjustedDenominatorMatchThePlot() throws IOException {
        // Deletions and called proteins precede the availability test. Extra copies stay in
        // the adjusted denominator. Only unavailable proteins and missing copies are removed.
        var stats = summarize("MICA\tS\t<MISSING>\t<MISSING>\t-1\t4\t4\tF\n"
                + "MICB\tS\t<MISSING>\t10:20\t10\t0\t4\tF\n"
                + "TAP1\tS\t01:01\t<MISSING>\t-1\t0\t2\tF\n"
                + "TAP2\tS\t01:02\t01:02\t2\t2\t2\tF\n"
                + "HLA-DPB1\tS\t01:02\t02:02\t30\t0\t2\tF\n"
                + "HLA-DRB4\tS\t01:02\t01:03\t0\t1\t2\tT");
        assertEquals(new T1kEvaluation.Stats(6,6,1,6,6,0,2,0,true), stats);
        assertEquals(List.of(HEADER,"MHC\t6\t2\t1\t1\t1\t1\t1\t1\t2\t4"), Files.readAllLines(output()));
    }

    @Test void summarizedScoresUseTheAuthorsPairedRowsAndReportIncompleteGrids() throws IOException {
        var stats = summarize(HLA
                + "HLA-A\tPrivate2\t02:02:01:new\t02:02:01:05\t30\t3\t3\tNA\n"
                + "KIR3DP1\tPrivate1\t0010101|0020101\t0020101\t25\t3\t3\tNA\n"
                + "KIR3DP1\tPrivate1\t0020101\t0020102\t31\t2\t3\tNA\n"
                + "HLA-A\tPrivate2\t01:02N|01:03Q\t01:02N\t0\t2\t2\tNA");
        assertEquals(new T1kEvaluation.Stats(5,5,2,2,3,2,3,1,false), stats);
        assertEquals(List.of(HEADER, "MHC\t3\t3\t3\t0\t0\t0\t0\t0\t3\t3",
                "KIR\t2\t1\t2\t0\t0\t0\t0\t0\t2\t2"), Files.readAllLines(output()));
    }

    @ParameterizedTest
    @ValueSource(strings = {"", "HLA-A\tS\t<INPUT_MISSING>\t<MISSING>\t-1\t0\tnan\tNA\n"})
    void emptyOrDisjointInputsHaveNoDenominator(String rows) throws IOException {
        var stats = summarize(rows);
        assertEquals(new T1kEvaluation.Stats(rows.isEmpty() ? 0 : 1,0,0,0,0,0,0,0,false), stats);
        assertEquals(List.of(HEADER), Files.readAllLines(output()));
    }

    @ParameterizedTest
    @ValueSource(strings = {
            "HLA-A\t\t01:01\t01:01\t30\t2\t2\tNA",
            "KRI2DL1\tS\t001\t001\t60\t3\t3\tNA",
            "HLA-A\tS\t\t01:01\t30\t2\t2\tNA",
            "HLA-A\tS\t01:01\t<MISS>\t-1\t0\tnan\tNA",
            "HLA-A\tS\t01:01|\t01:01\t12\t2\t2\tNA",
            "HLA-A\tS\t01:01\t01:01\tNaN\t2\t2\tNA",
            "HLA-A\tS\t01:01\t01:01\t12\t5\t4\tNA",
            "HLA-A\tS\t01:01\t01:01\t12\t-1\t4\tNA",
            "HLA-A\tS\t01:01\t01:01\t12\t3\t2\tNA",
            "HLA-A\tS\t01:01\t01:01\t12\t0\tnan\tNA",
            "HLA-A\tS\t01:01\t01:01\t12\t2\t2\tunknown",
            "HLA-A\tS\t<INPUT_MISSING>\t01:01\t12\t0\t4\tNA",
            "HLA-A\tS\t<INPUT_MISSING>\t<INPUT_MISSING>\t0\t0\tnan\tNA",
            "HLA-A\tS\t01:01\t<MISSING>\t-1\t2\t2\tNA",
            "HLA-A\tS\t01:01\t01:01\t12\t2\t2",
            "HLA-A\tS\t01:01\t01:01\t12\t2\t2\tNA\t"
    })
    void malformedRowAfterValidDataLeavesNoAggregate(String row) {
        assertThrows(IOException.class, () -> summarize(HLA + row));
        assertFalse(Files.exists(output()));
    }

    @Test void wrongHeaderIsNotAcceptedAsAnEvaluationTable() throws IOException {
        Path input = Files.writeString(tmp.resolve("wrong.tsv"), "gene\tsample\talleles1\talleles2\n");
        assertThrows(IOException.class, () -> T1kEvaluation.summarize(input, output()));
        assertFalse(Files.exists(output()));
    }

    @Test void truncatedGzipFailsBeforePublishing() throws IOException {
        Path file = gzip(INPUT + HLA);
        byte[] data = Files.readAllBytes(file);
        Files.write(file, Arrays.copyOf(data, data.length - 2));
        assertThrows(IOException.class, () -> T1kEvaluation.summarize(file, output()));
        assertFalse(Files.exists(output()));
    }

    @Test void existingAggregateIsPreserved() throws IOException {
        Files.writeString(output(), "preserve");
        assertThrows(FileAlreadyExistsException.class, () -> summarize(HLA));
        assertEquals("preserve", Files.readString(output()));
    }

    @Test void sourceOptionSpellingsAndUnresolvedCopiesRemainInTheDenominator() throws IOException {
        String rows = "HLA-A\tS\t01:01/02\t01:02*\t3\t2\t2\tNA\n"
                + "HLA-A\tS\t<UNKNOWN>\t<MISSING>\t-1\t4\t4\tNA\n"
                + "HLA-B\tS\t01:01*|02:01\t01:01/03\t10\t2\t2\tNA\n";
        assertEquals(new T1kEvaluation.Stats(3,3,1,2,3,0,3,0,true), summarize(rows));
    }

    @Test void baselineOnlyC4CopiesAreExcludedFromReportedRegions() throws IOException {
        var stats = summarize("C4A\tS\t<UNKNOWN>\t<INPUT_MISSING>\t0\t0\tnan\tNA\n"
                + "C4B\tS\t<MISSING>\t<INPUT_MISSING>\t0\t0\tnan\tNA\n" + HLA);
        assertEquals(new T1kEvaluation.Stats(3,1,1,1,1,0,1,0,true), stats);
    }

    @ParameterizedTest
    @ValueSource(strings={"C4A\tS\t01:01\t01:01\t3\t2\t2\tNA",
            "HLA-A\tS\t01:02\t<UNKNOWN>\t-1\t0\t2\tNA",
            "HLA-A\tS\t01:02**\t01:02\t1\t2\t2\tNA",
            "HLA-A\tS\t01/02:03\t01:03\t1\t2\t2\tNA",
            "HLA-A\tS\t01:01/02|01:03\t01:03\t1\t2\t2\tNA",
            "HLA-A\tS\t01:02/\t01:03\t1\t2\t2\tNA"})
    void restrictExtraSyntaxToUnambiguousConvertedForms(String invalid) {
        assertThrows(IOException.class, () -> summarize(invalid+"\n"));
        assertFalse(Files.exists(output()));
    }
}
