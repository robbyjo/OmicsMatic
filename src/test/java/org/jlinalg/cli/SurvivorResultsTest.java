/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class SurvivorResultsTest {
    @TempDir Path dir;
    private static final List<String> INPUTS = List.of("A", "B", "C");
    private static final String META = "##fileformat=VCFv4.1\n##source=SURVIVOR\n";
    private static final String COLUMNS = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t";
    private static final String HEADER = META + COLUMNS + "s\ts_1\tt\n";
    private static final String TABLE = "chrom\tpos\tid\tsvtype\tchr2\tend\tlength\tstrands\tsupport"
            + "\tsupport_vector\tsupporting_inputs\n";
    private static final String ROW = "chr7\t900\tcall1\tN\t<DEL>\t60\tPASS\tSUPP=2;SUPP_VEC=101;"
            + "SVLEN=-125;SVTYPE=DEL;SVMETHOD=SURVIVOR1.0.6;CHR2=chr7;END=1025;STRANDS=+-"
            + "\tGT:PSV:LN:DR:ST:QV:TY:ID:RAL:AAL:CO"
            + "\t0/1:NA:125:8,5:+-:60:DEL:id:1:NA:NA:chr7_900-chr7_1025"
            + "\t./.:NaN:0:0,0:--:NaN:NaN:NaN:NAN:NAN:NAN"
            + "\t./.:NA:125:0,5:+-:60:DEL:k:NA:NA:chr7_902-chr7_1027,chr7_901-chr7_1026\n";

    private SurvivorResults.Summary audit(String contents, String version, int min) throws IOException {
        Path vcf = Files.writeString(dir.resolve("merge.vcf"), contents);
        return SurvivorResults.audit(vcf, dir.resolve("result.tsv"), version, min, INPUTS);
    }

    private void rejects(String contents, String message) {
        IOException error = assertThrows(IOException.class, () -> audit(contents, "1.0.6", 2));
        assertTrue(error.getMessage().contains(message), error::getMessage);
        assertFalse(Files.exists(dir.resolve("result.tsv")));
    }

    @Test void preservesSignedLengthInputOrderAndRenamedSamples() throws IOException {
        var summary = audit(HEADER + ROW, "1.0.6", 2);
        assertEquals(1L, summary.records());
        assertEquals(List.of("s", "s_1", "t"), summary.samples());
        assertEquals(TABLE + "chr7\t900\tcall1\tDEL\tchr7\t1025\t-125\t+-\t2\t101\tA,C\n",
                Files.readString(dir.resolve("result.tsv")));
    }

    @Test void legacyKeepsFractionalAverageAndDuplicateNames() throws IOException {
        String row = "1\t10\tDEL000SUR\tN\t<DEL>\t.\tPASS\tSUPP=2;SUPP_VEC=011;"
                + "AVGLEN=143.5;SVTYPE=DEL;SVMETHOD=SURVIVORv2;CHR2=1;END=154;STRANDS=+-"
                + "\tGT:PSV:LN:DR:ST:TY:CO\t./.:NaN:0:0,0:--:NaN:NaN"
                + "\t0/1:NA:143:0,3:+-:DEL:1_10-1_153\t1/1:NA:144:0,9:+-:DEL:1_10-1_154\n";
        var summary = audit(META + COLUMNS + "s\ts\tt\n" + row, "1.0.3", 2);
        assertEquals(List.of("s", "s", "t"), summary.samples());
        assertEquals(TABLE + "1\t10\tDEL000SUR\tDEL\t1\t154\t143.5\t+-\t2\t011\tB,C\n",
                Files.readString(dir.resolve("result.tsv")));
    }

    @Test void headerAloneHasZeroRecords() throws IOException {
        var summary = audit(HEADER, "1.0.6", 3);
        assertEquals(0L, summary.records());
        assertEquals(TABLE, Files.readString(dir.resolve("result.tsv")));
    }

    @Test void usesLiteralUnphasedReferenceExceptionEvenWhenCoordinatesArePresent() throws IOException {
        String reference = ROW.replace("0/1:", "0/0:").replace("SUPP=2;SUPP_VEC=101", "SUPP=1;SUPP_VEC=001");
        var summary = audit(HEADER + reference + ROW.replace("0/1:", "0|0:"), "1.0.6", 1);
        assertEquals(2L, summary.records());
        assertEquals(TABLE + "chr7\t900\tcall1\tDEL\tchr7\t1025\t-125\t+-\t1\t001\tC\n"
                + "chr7\t900\tcall1\tDEL\tchr7\t1025\t-125\t+-\t2\t101\tA,C\n",
                Files.readString(dir.resolve("result.tsv")));
    }

    @Test void translocationCanEndAtALowerCoordinateOnAnotherContig() throws IOException {
        String row = ROW.replace("<DEL>", "N[chr2:25[").replace("DEL", "TRA")
                .replace("SVLEN=-125", "SVLEN=0").replace("CHR2=chr7;END=1025", "CHR2=chr2;END=25")
                .replace("-chr7_10", "-chr2_");
        audit(HEADER + row, "1.0.6", 2);
        assertEquals(TABLE + "chr7\t900\tcall1\tTRA\tchr2\t25\t0\t+-\t2\t101\tA,C\n",
                Files.readString(dir.resolve("result.tsv")));
    }

    @Test void rejectsMalformedOrIncompleteHeadersAndTruncation() {
        rejects("", "Empty");
        rejects(COLUMNS + "s\ts_1\tt\n", "VCFv4.1");
        rejects(HEADER.replace("SURVIVOR", "other"), "source");
        rejects(HEADER.replace("FORMAT", "OTHER"), "#CHROM");
        rejects(HEADER.replace("s_1\t", ""), "sample");
        rejects(HEADER.replace("s_1", ""), "sample");
        rejects(HEADER + ROW.stripTrailing(), "Unterminated");
    }

    @Test void rejectsShortRowsAndWrongFormat() {
        rejects(HEADER + ROW.substring(0, ROW.lastIndexOf('\t')) + "\n", "column");
        rejects(HEADER + ROW.replace(":CO\t", ":OTHER\t"), "FORMAT");
        rejects(HEADER + ROW.replace("0/1:NA:125:8,5:+-:60:DEL:id:1:NA:NA:", "0/1:"), "FORMAT");
    }

    @Test void rejectsBadSupportOrThreshold() {
        rejects(HEADER + ROW.replace("SUPP=2", "SUPP=3"), "SUPP disagrees");
        rejects(HEADER + ROW.replace("101;", "11;"), "SUPP_VEC");
        rejects(HEADER + ROW.replace("101;", "1x1;"), "SUPP_VEC");
        IOException error = assertThrows(IOException.class, () -> audit(HEADER + ROW, "1.0.6", 3));
        assertTrue(error.getMessage().contains("minimum"));
    }

    @Test void rejectsBitAndCoordinateDisagreement() {
        rejects(HEADER + ROW.replace("101;", "110;"), "GT/CO");
        rejects(HEADER + ROW.replace("chr7_900-chr7_1025", "NAN"), "GT/CO");
        rejects(HEADER + ROW.replace("chr7_901-chr7_1026", "chr7_901-chr7_"), "FORMAT/CO");
        rejects(HEADER + ROW.replace("0/1:", "0/0:"), "GT/CO");
    }

    @Test void rejectsInvalidRequiredInfoAndPosition() {
        rejects(HEADER + ROW.replace("SVTYPE=DEL", "SVTYPE=unknown"), "SVTYPE");
        rejects(HEADER + ROW.replace("END=1025", "END=-1"), "END");
        rejects(HEADER + ROW.replace("900\t", "0\t"), "POS");
        rejects(HEADER + ROW.replace("SVLEN=-125", "AVGLEN=125"), "SVLEN");
        rejects(HEADER + ROW.replace("SVLEN=-125", "SVLEN=NaN"), "SVLEN");
        rejects(HEADER + ROW.replace("STRANDS=+-", "STRANDS=??"), "STRANDS");
        rejects(HEADER + ROW.replace("SUPP=2", "SUPP=2;SUPP=2"), "duplicate");
    }

    @Test void reportsFailingRecordAndDiscardsPartialTable() throws IOException {
        rejects(HEADER + ROW + ROW.replace("END=1025;", ""), "record 2");
        try (var files = Files.list(dir)) {
            assertEquals(List.of(dir.resolve("merge.vcf")), files.toList());
        }
    }
}
