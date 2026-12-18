/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import java.io.IOException;
import java.nio.file.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;

class SurvivorInputTest {
    @TempDir Path dir;

    private static final String META = "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=90000>\n";
    private static final String COLUMNS = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO";
    private static final String SITES = META + COLUMNS + "\n";
    private static final String HEADER = META + COLUMNS + "\tFORMAT\tS\n";
    private static final String DEL = "chr1\t100\t.\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=220;SVLEN=-120";
    private static final String ROW = DEL + "\tGT:DR:DV\t0/1:9:3\n";

    private SurvivorInput.Summary validate(String data, boolean p248) throws IOException {
        Path input = Files.writeString(dir.resolve("calls.vcf"), data);
        SurvivorInput.Summary summary = SurvivorInput.validate(input, p248);
        assertEquals(data, Files.readString(input));
        return summary;
    }

    @Test void acceptsHeaderOnlyWithOrWithoutSample() throws IOException {
        assertEquals(new SurvivorInput.Summary("S", 0, 0), validate(HEADER, false));
        assertEquals(new SurvivorInput.Summary(".", 0, 0), validate(SITES, true));
    }

    @Test void acceptsUnphasedSnifflesCallWithoutTrailingPhaseSet() throws IOException {
        String data = HEADER + DEL + "\tGT:GQ:DR:DV:PS\t0/1:20:4:3\n";
        assertEquals(new SurvivorInput.Summary("S", 1, 0), validate(data, true));
        assertThrows(IOException.class, () -> validate(data.replace("0/1:", "1|0:"), true));
    }

    @Test void readsLiteralAndSymbolicPbsvCallsInOriginalOrder() throws IOException {
        String data = HEADER
                + "chr1\t4000\tpbsv.DEL.0\tG" + "A".repeat(90)
                + "\tG\t.\tPASS\tSVTYPE=DEL;END=4090;SVLEN=-90\tGT:AD:DP:SAC\t0/1:8,16:24:4,4,8,8\n"
                + "chr1\t60\tpbsv.DUP.2\tN\t<DUP:TANDEM>\t3.5\tLowDepth;NearGap\t"
                + "IMPRECISE;SVLEN=59;SVTYPE=DUP;END=119\tGT:DP:AD\t1|0:3:1,2\n"
                + "chr1\t80\t.\tA\t<INS:ME:ALU>\t.\tPASS\tSVTYPE=INS;END=80;SVLEN=95\tGT\t./.\n"
                + ROW;
        assertEquals(new SurvivorInput.Summary("S", 4, 0), validate(data, true));
    }

    @Test void acceptsLegacyIntermediateWithRepeatedNamesAndFractionalAverage() throws IOException {
        String header = "##fileformat=VCFv4.1\n##source=SURVIVOR\n" + COLUMNS + "\tFORMAT\tS\tS\tT\n";
        String data = header + "chr1\t100\tDEL000SUR\tN\t<DEL>\t.\tPASS\tSUPP=2;SUPP_VEC=101;"
                + "AVGLEN=120.5;SVTYPE=DEL;SVMETHOD=SURVIVORv2;CHR2=chr1;END=220;CIPOS=-6,3;CIEND=-6,3;STRANDS=+-"
                + "\tGT:PSV:LN:DR:ST:TY:CO\t0/1:NA:120:0,12:+-:DEL:chr1_100-chr1_220"
                + "\t./.:NaN:0:0,0:--:NaN:NaN\t0/1:NA:121:0,8:+-:DEL:chr1_101-chr1_222\n";
        assertEquals(new SurvivorInput.Summary("S,S,T", 1, 0), validate(data, false));
        assertThrows(IOException.class, () -> validate(data, true));
        assertThrows(IOException.class, () -> validate(data.replace("##source=SURVIVOR\n", ""), false));
    }

    @ParameterizedTest
    @ValueSource(strings = {"C[chr2:800[", "C]chr2:800]", "[chr2:800[C", "]chr2:800]C"})
    void breakendsHaveCoordinatesButNoMeasurableEventLength(String alt) throws IOException {
        String data = HEADER + "chr1\t10\tpbsv.BND.3\tC\t" + alt + "\t.\tPASS\tSVTYPE=BND;MATEID=other\tGT\t./.\n";
        assertEquals(new SurvivorInput.Summary("S", 1, 0), validate(data, false));
        assertEquals(new SurvivorInput.Summary("S", 1, 1), validate(data, true));
    }

    @Test void countsRatherThanDropsLargeAndIndeterminateEvents() throws IOException {
        String data = SITES
                + "chr1\t100\t.\tN\t<INV>\t.\tPASS\tEND=20099;SVTYPE=INV\n"
                + "chr1\t100\t.\tN\t<INV>\t.\tPASS\tEND=20100;SVTYPE=INV\n"
                + "chr1\t100\t.\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;SVLEN=-19999\n"
                + "chr1\t100\t.\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;SVLEN=-20000\n"
                + "chr1\t100\t.\tN\t<INS>\t.\tPASS\tSVTYPE=INS;END=100;SVLEN=20001\n"
                + "chr1\t100\t.\tN\t<INS>\t.\tPASS\tSVTYPE=INS;END=100;SVLEN=.\n"
                + "chr1\t100\t.\tN\t<TRA>\t.\tPASS\tSVTYPE=TRA;CHR2=chr2;END=90;SVLEN=0\n"
                + "chr1\t100\t.\tA\tA" + "C".repeat(20000) + "\t.\tPASS\tSVTYPE=INS\n"
                + "chr1\t100\t.\tACGT\tA\t.\tPASS\tSVTYPE=DEL\n";
        assertEquals(new SurvivorInput.Summary(".", 9, 6), validate(data, true));
        assertEquals(new SurvivorInput.Summary(".", 9, 0), validate(data, false));
    }

    @Test void rejectsIncompleteFilesAndMalformedHeaders() {
        for (String invalid : new String[]{"", META, COLUMNS + "\n", HEADER.stripTrailing(),
                HEADER + ROW.stripTrailing(), HEADER + ROW + COLUMNS + "\n", HEADER + ROW + "\n",
                HEADER.replace(",length=90000", ""), HEADER.replace("length=90000", "length=x"),
                HEADER.replace("\tFORMAT\tS", "\tFORMAT"), HEADER.replace("\tFORMAT\tS", "\tFORMAT\t"),
                HEADER.replace("POS", "START"), HEADER + ROW.replace("9:3", "9"),
                HEADER + ROW.replace("\t0/1:9:3", ""), HEADER + ROW.replace("9:3", "9:\0")}) {
            assertThrows(IOException.class, () -> validate(invalid, false), invalid);
        }
    }

    @ParameterizedTest
    @ValueSource(strings = {"END=220", "SVTYPE=DEL", "SVTYPE=DEL;END=220;SVTYPE=DEL",
            "SVTYPE=DEL;END=220;END=220", "SVTYPE=DEL;END=220;STRANDS=+", "SVTYPE=DEL;END=220;CT=3",
            "SVTYPE=DEL;END=220;XSVLEN=120", "SVTYPE=DEL;END=220;SVLEN=-120,300",
            "SVTYPE=DEL;END=220;SVLEN=-2147483648", "SVTYPE=DEL;END=220;AVGLEN=NaN",
            "SVTYPE=DEL;END=220;CHR2=chr2", "SVTYPE=DEL;END=220;SUPP_VEC=1", "SVTYPE=DEL;END=-90",
            "SVTYPE=DEL;END=100", "SVTYPE=DEL;END=90", "SVTYPE=DEL;END=90001", "SVTYPE=DEL;END=220junk",
            "SVTYPE=DEL;SVLEN=2147483647", "SVTYPE=DEL;END=220;SVLEN=", "SVTYPE=DEL;END=220;;PASS",
            "SVTYPE=DEL,INS;END=220", "SVTYPE=DELETED;END=220", "SVTYPE=INV;END=220", "SVTYPE=.;END=220"})
    void rejectsInvalidOrAmbiguousStructuralAnnotations(String info) {
        String data = SITES + DEL.substring(0, DEL.indexOf("SVTYPE")) + info + "\n";
        IOException error = assertThrows(IOException.class, () -> validate(data, false));
        assertTrue(error.getMessage().contains("record 1"));
    }

    @Test void rejectsUnsafeCoordinatesAllelesAndGenotypes() {
        for (String bad : new String[]{ROW.replace("100", "0"), ROW.replace("100", "2147483648"),
                ROW.replace("<DEL>", "<DEL>,<DUP>"), ROW.replace("<DEL>", "."), ROW.replace("N\t<DEL>", ".\t<DEL>"),
                ROW.replace("0/1", "1/2"), ROW.replace("0/1", "1"), ROW.replace("GT:DR", "DR:GT"),
                ROW.replace("GT:DR", "GT:GT"), ROW.replace("9:3", ":3"), ROW.replace("9:3", "9:3\t1/1:2:3"),
                ROW.replace("\t.\tPASS", "\tNaN\tPASS")}) {
            assertThrows(IOException.class, () -> validate(HEADER + bad, false), bad);
        }
        String multi = HEADER.replace("\tS\n", "\tS\tT\n") + DEL + "\tGT\t0/1\t1/1\n";
        assertThrows(IOException.class, () -> validate(multi, false));
    }

    @ParameterizedTest
    @ValueSource(strings = {"C[chr2:800]", "C[chr2:800[C", "[chr2:800[", "C[chr2:0[", "C[chr2:2147483648[",
            "C[chr2:800", "C[chr2:8:9[", "<BND>"})
    void rejectsMalformedOrMissingBreakendMate(String alt) {
        String data = SITES + "chr1\t10\t.\tC\t" + alt + "\t.\tPASS\tSVTYPE=BND\n";
        assertThrows(IOException.class, () -> validate(data, false));
    }
}
