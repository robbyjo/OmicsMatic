/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.zip.GZIPOutputStream;

import static java.nio.charset.StandardCharsets.UTF_8;
import static org.junit.jupiter.api.Assertions.*;

class AbiSdsResultsTest {
    @TempDir Path dir;
    private final List<String> warnings = new ArrayList<>();
    private static final String FILE = "EmbeddedFile\tFileA\nRun DateTime\tFri May 15 17:10:28 BST 2009\n"
            + "Operator\t\nThermalCycleParams\t\n";
    private static final String HEADER = "SDS 2.3 RQ Results\t1.2\nFilename\tTest.sdm\nAssay Type\tRQ Study\n"
            + FILE + FILE.replace("FileA", "FileB") + "\n"
            + "# \tPlate\tPos\tFlag\tSample\tDetector\tTask\tCt\tDelta Ct\tAvg Delta Ct\t?Ct SE\tDelta Delta Ct SD"
            + "\tRQ\tRQ Min\tRQ Max\tOmit\tHMD\tFOS\tLME\tNAW\tEW\tBPR\tHRN\tHNS\tEAF\tBAF\tTAF\tCAF\tHSD\tGBO\n";
    private static final String FOOTER = "\n\nPlateID\tNAP\tLPL\t\t\nAF22\t\t\t\t";
    private static final String ROW = "1\tControl\tA1\tPassed\tSample01\tRef\tEndogenous Control\t11.2300"
            + "\t".repeat(8) + "FALSE";

    private boolean read(byte[] data) throws IOException {
        return AbiSdsResults.read(Files.write(dir.resolve("source"), data), dir, warnings);
    }

    private void reject(byte[] data) {
        assertThrows(IOException.class, () -> read(data));
        assertFalse(Files.exists(dir.resolve("wells.tsv")));
        assertFalse(Files.exists(dir.resolve("summary.tsv")));
        assertTrue(warnings.isEmpty());
    }

    private void reject(String text) {
        reject(text.getBytes(UTF_8));
    }

    @ParameterizedTest
    @ValueSource(strings = {"\r", "\n", "\r\n"})
    void preservesReplicateCallsOmissionsAndVariableWidthQualityFields(String newline) throws IOException {
        String partial = "2\tControl\tA2\tFlagged\tSample01\tGene\tTarget\tUndetermined"
                + "\t".repeat(8) + "FALSE\tTRUE\t\t\tTRUE";
        String omitted = "3\tControl\tA3\tPassed\tSample01\tGene\tTarget\t20.10"
                + "\t\t18.260761\t0.12850673\t0\t1\t0.63558001\t1.5718304\tTRUE";
        String flagged = "4\tControl\tP24\tFlagged\tSample01\tGene\tTarget\t1.87E1"
                + "\t".repeat(8) + "FALSE";
        String input = HEADER + String.join("\n", ROW + "\t".repeat(14), partial, omitted, flagged) + FOOTER;
        assertTrue(read(input.replace("\n", newline).getBytes(UTF_8)));
        assertEquals(List.of(
                "row_id\tplate\tposition\tflag\tsample_id\tdetector\ttask\tct\tomit\tqc_flags",
                "1\tControl\tA1\tPassed\tSample01\tRef\tEndogenous Control\t11.2300\tFALSE\t",
                "2\tControl\tA2\tFlagged\tSample01\tGene\tTarget\tUndetermined\tFALSE\tHMD;NAW",
                "3\tControl\tA3\tPassed\tSample01\tGene\tTarget\t20.10\tTRUE\t",
                "4\tControl\tP24\tFlagged\tSample01\tGene\tTarget\t1.87E1\tFALSE\t"),
                Files.readAllLines(dir.resolve("wells.tsv")));
        assertEquals(List.of(
                "sds_version\texport_version\twells\tplates\tsamples\tdetectors\tnumeric_ct\tundetermined"
                        + "\tflagged\tomitted\twith_qc_flags\tendogenous_controls\tpassed_numeric",
                "2.3\t1.2\t4\t1\t1\t2\t3\t1\t2\t1\t1\t1\t1"), Files.readAllLines(dir.resolve("summary.tsv")));
        for (String type : List.of("EXPORTED CT", "WELL QC", "UNDETERMINED", "REPLICATES"))
            assertTrue(warnings.stream().anyMatch(w -> w.startsWith(type)), type);
    }

    @Test void missingOrOmittedCallsGiveNoResultWithAuditTables() throws IOException {
        String missing = ROW.replace("11.2300", "Undetermined");
        String omitted = ROW.replace("1\tControl\tA1", "2\tControl\tA2").replace("FALSE", "TRUE");
        assertFalse(read((HEADER + missing + "\n" + omitted + FOOTER).getBytes(UTF_8)));
        assertEquals(3, Files.readAllLines(dir.resolve("wells.tsv")).size());
        assertEquals("2.3\t1.2\t2\t1\t1\t1\t1\t1\t0\t1\t0\t2\t0", Files.readAllLines(dir.resolve("summary.tsv")).get(1));
        assertTrue(warnings.stream().anyMatch(w -> w.startsWith("NO_RESULT")));
    }

    @Test void malformedStudyRejectedBeforeWriting() {
        for (String invalid : List.of("", HEADER.replace("2.3", "1.5.1"), HEADER.replace("1.2", "1.1"),
                HEADER.replace("Test.sdm", ""), HEADER.replace("RQ Study", "Other"), HEADER.replace(FILE, "").replace(FILE.replace("FileA", "FileB"), ""),
                HEADER.replace("Operator", "Bad"), HEADER.replace("Ct\tDelta Ct", "Ct\tCt"),
                HEADER.replace("GBO", ""), HEADER.replace("\n\n", "\n"))) reject(invalid + ROW + FOOTER);
        reject(HEADER + FOOTER);
        reject(HEADER);
        reject("");
    }

    @Test void invalidWellIdentityOrQualityRejected() {
        for (String invalid : List.of(ROW.replace("A1", "P25"), ROW.replace("A1", "A0"),
                ROW.replace("Sample01", " "), ROW.replace("Ref", "Ref "), ROW.replace("Control", "Con\000trol"),
                ROW.replace("Passed", "Unknown"), ROW.replace("FALSE", ""), ROW.replace("FALSE", "0"),
                ROW.substring(0, ROW.lastIndexOf('\t')), ROW + "\tbad", ROW + "\t".repeat(15),
                ROW.replace("\t".repeat(8), "\tNaN" + "\t".repeat(7)), ROW + "\n" + ROW.replace("A1", "A2"),
                ROW + "\n2" + ROW.substring(1))) reject(HEADER + invalid + FOOTER);
        for (String ct : List.of("", "missing", "Undetermined ", "NaN", "Inf", "1e999", "0", "-1", "0x1p3", "1,2"))
            reject(HEADER + ROW.replace("11.2300", ct) + FOOTER);
    }

    @Test void footerRequiredAndConsumedToEnd() {
        for (String invalid : List.of("", "\n\n", "\n\nPlateID\tNAP\tLPL", FOOTER.replace("LPL", "Bad"),
                FOOTER.replace("AF22", "AF22\tBad"), FOOTER + "\nAF22\t\t", FOOTER + "\tspill",
                FOOTER + "\n\n" + ROW, FOOTER.replace("AF22\t\t\t\t", "AF22")))
            reject(HEADER + ROW + invalid);
    }

    private static byte[] gzip(String... members) throws IOException {
        var out = new ByteArrayOutputStream();
        for (String text : members) {
            try (var member = new GZIPOutputStream(out)) {
                member.write(text.getBytes(UTF_8));
            }
        }
        return out.toByteArray();
    }

    @Test void concatenatedGzipAcceptsSamePositionOnDifferentPlates() throws IOException {
        String second = ROW.replace("1\tControl", "2\tTreatment");
        byte[] data = gzip("\uFEFF" + HEADER.replace("?Ct SE", "\u0394Ct SE") + ROW.substring(0, 5),
                ROW.substring(5) + "\n" + second + FOOTER + "\nAF23\tTRUE\tFALSE\n");
        assertTrue(read(data));
        assertEquals("2.3\t1.2\t2\t2\t1\t1\t2\t0\t0\t0\t0\t2\t2", Files.readAllLines(dir.resolve("summary.tsv")).get(1));
        assertTrue(warnings.stream().anyMatch(w -> w.startsWith("PLATE QC")));
    }

    @Test void corruptBytesNeverPublishPartialResults() throws IOException {
        byte[] data = gzip(HEADER + ROW, FOOTER);
        reject(Arrays.copyOf(data, data.length - 1));
        reject(Arrays.copyOf(data, data.length + 1));
        data[data.length - 8] ^= 1;
        reject(data);
        byte[] malformed = (HEADER + ROW + FOOTER).getBytes(UTF_8);
        malformed[HEADER.indexOf("Test.sdm")] = (byte) 0xff;
        reject(malformed);
    }

    @Test void existingOutputPreserved() throws IOException {
        Path summary = Files.writeString(dir.resolve("summary.tsv"), "prior");
        assertThrows(IOException.class, () -> read((HEADER + ROW + FOOTER).getBytes(UTF_8)));
        assertEquals("prior", Files.readString(summary));
        assertFalse(Files.exists(dir.resolve("wells.tsv")));
    }
}
