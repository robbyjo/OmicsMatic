/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.CsvSource;
import org.junit.jupiter.params.provider.ValueSource;
import static org.junit.jupiter.api.Assertions.*;

class SvimAsmVcfTest {
    @TempDir Path dir;
    private static final String READS = "##INFO=<ID=READS,Number=.,Type=String,Description=\"Names of all supporting reads\">\n";
    private static final String HEADER = "##fileformat=VCFv4.2\n##fileDate=2026-01-01|01:00:00AM|UTC|+0000\n"
            + "##source=SVIM-asm-v1.0.3\n##contig=<ID=chr10,length=1600>\n##contig=<ID=chr2,length=2000>\n"
            + READS + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSample\n";
    private static final String TABLE = "chrom\tpos\tid\tsvtype\tend\tsvlen\tfilter\tgt\tcn\tcutpaste\treads\n";
    private static final String DEL = "chr2\t10\tsvim_asm.DEL.1\tA" + "C".repeat(50) + "\tA\t.\tPASS\t"
            + "SVTYPE=DEL;END=60;SVLEN=-50;READS=contig:5,h2\tGT\t1/1\n";
    private static final String INS = "chr2\t75\tsvim_asm.INS.1\tC\tC" + "T".repeat(60)
            + "\t.\tPASS\tSVTYPE=INS;CUTPASTE;END=75;SVLEN=60;READS=h1\tGT\t1/0\n";
    private static final String INV = "chr2\t90\tsvim_asm.INV.1\t" + "A".repeat(50) + "\t" + "T".repeat(50)
            + "\t.\tincomplete_inversion\tSVTYPE=INV;END=139;READS=h2\tGT\t0/1\n";
    private static final String TAN = "chr2\t160\tsvim_asm.DUP_TANDEM.1\tN\t<DUP:TANDEM>\t.\tnot_fully_covered\t"
            + "SVTYPE=DUP:TANDEM;END=209;SVLEN=50;READS=h2\tGT:CN\t0/1:3\n";
    private static final String INT = "chr2\t220\tsvim_asm.DUP_INT.1\tN\t<DUP:INT>\t.\tPASS\t"
            + "SVTYPE=DUP:INT;CUTPASTE;END=269;SVLEN=50;READS=h1\tGT\t1/1\n";

    private String run(String input, String version, long expected) throws IOException {
        Path vcf = Files.writeString(dir.resolve("variants.vcf"), input), table = dir.resolve("calls.tsv");
        assertEquals(expected, SvimAsmVcf.summarize(vcf, table, "Sample", version));
        assertEquals(input, Files.readString(vcf));
        return Files.readString(table);
    }

    private void reject(String text) throws IOException {
        Path vcf = Files.writeString(dir.resolve("variants.vcf"), text), table = dir.resolve("calls.tsv");
        assertThrows(IOException.class, () -> SvimAsmVcf.summarize(vcf, table, "Sample", "1.0.3"));
        assertEquals(text, Files.readString(vcf));
        assertFalse(Files.exists(table));
    }

    @ParameterizedTest @ValueSource(strings={"1.0.2","1.0.3"})
    void studyCallsKeepEvidenceAndGenotypes(String version) throws IOException {
        assertEquals(TABLE
                + "chr2\t10\tsvim_asm.DEL.1\tDEL\t60\t-50\tPASS\t1/1\t.\tfalse\tcontig:5,h2\n"
                + "chr2\t75\tsvim_asm.INS.1\tINS\t75\t60\tPASS\t1/0\t.\ttrue\th1\n"
                + "chr2\t90\tsvim_asm.INV.1\tINV\t139\t.\tincomplete_inversion\t0/1\t.\tfalse\th2\n"
                + "chr2\t160\tsvim_asm.DUP_TANDEM.1\tDUP:TANDEM\t209\t50\tnot_fully_covered\t0/1\t3\tfalse\th2\n"
                + "chr2\t220\tsvim_asm.DUP_INT.1\tDUP:INT\t269\t50\tPASS\t1/1\t.\ttrue\th1\n",
                run(HEADER.replace("1.0.3", version) + DEL + INS + INV + TAN + INT, version, 5));
    }

    @Test void headerOnly() throws IOException {
        assertEquals(TABLE, run(HEADER, "1.0.3", 0));
    }

    @Test void defaultHaploidUsesDiploidLookingGtAndOmitsReadNames() throws IOException {
        assertEquals(TABLE + "chr2\t10\tsvim_asm.DEL.1\tDEL\t60\t-50\tPASS\t1/1\t.\tfalse\t.\n",
                run(HEADER.replace(READS,"") + DEL.replace(";READS=contig:5,h2",""), "1.0.3", 1));
    }

    @Test void contigEdgesPreserveOriginalLengthsAndEmptyAnchors() throws IOException {
        String text = "chr2\t1\tsvim_asm.INS.1\t\t" + "C".repeat(50)
                + "\t.\tPASS\tSVTYPE=INS;END=0;SVLEN=50;READS=h\tGT\t1/1\n"
                + "chr2\t1\tsvim_asm.DEL.1\t" + "A".repeat(50)
                + "\t\t.\tPASS\tSVTYPE=DEL;END=50;SVLEN=-50;READS=h\tGT\t1/1\n"
                + "chr2\t2000\tsvim_asm.INS.2\tA\tA" + "C".repeat(50)
                + "\t.\tPASS\tSVTYPE=INS;END=2000;SVLEN=0;READS=h\tGT\t1/1\n";
        assertEquals(TABLE + "chr2\t1\tsvim_asm.INS.1\tINS\t0\t50\tPASS\t1/1\t.\tfalse\th\n"
                + "chr2\t1\tsvim_asm.DEL.1\tDEL\t50\t-50\tPASS\t1/1\t.\tfalse\th\n"
                + "chr2\t2000\tsvim_asm.INS.2\tINS\t2000\t0\tPASS\t1/1\t.\tfalse\th\n",
                run(HEADER + text,"1.0.3",3));
    }

    private static String side(boolean first, String alt) {
        return (first ? "chr2\t200\tsvim_asm.BND.1" : "chr10\t120\tsvim_asm.BND.2")
                + "\tN\t" + alt + "\t.\tPASS\tSVTYPE=BND;READS=h\tGT\t1/1\n";
    }

    @ParameterizedTest
    @CsvSource({"N[chr10:120[,]chr2:200]N","N]chr10:120],N]chr2:200]",
            "]chr10:120]N,N[chr2:200[","[chr10:120[N,[chr2:200[N"})
    void allFourBreakendOrientationsCountBothRecords(String a, String b) throws IOException {
        assertEquals(TABLE + "chr2\t200\tsvim_asm.BND.1\tBND\t.\t.\tPASS\t1/1\t.\tfalse\th\n"
                + "chr10\t120\tsvim_asm.BND.2\tBND\t.\t.\tPASS\t1/1\t.\tfalse\th\n",
                run(HEADER + side(true,a) + side(false,b), "1.0.3", 2));
    }

    @Test void wrongReleaseSampleOrTruncation() throws IOException {
        reject(HEADER.replace("1.0.3", "1.0.2"));
        reject(HEADER.replace("SVIM-asm", "SVIM"));
        reject(HEADER.replace("Sample", "Other"));
        reject(HEADER.replace("Sample", "Sample\tExtra"));
        reject(HEADER.replace(READS, READS + READS));
        reject(HEADER.replace("chr10", "chr2"));
        reject(HEADER + DEL.stripTrailing());
        reject("");
    }

    @Test void malformedCallerFieldsRemovePartialOutput() throws IOException {
        for (String bad : new String[] {
                DEL, INS.replace("1/0","1|0"), INS.replace("chr2","unknown"), INS.replace("75\t","3000\t"),
                INS.replace("SVLEN=60","SVLEN=60;END=75"), INS.replace("END=75","END=74"),
                INS.replace(";READS=h1",""), INS.replace("READS=h1","READS="),
                INV.replace("END=139","END=139;SVLEN=50"), INV.replace("END=139","END=140"),
                TAN.replace("GT:CN","GT"), TAN.replace("0/1:3","0/1:1"), TAN.replace("<DUP:TANDEM>","<DUP>"),
                INT.replace("PASS","unknown"), INT.replace("220","0"), INT.replace("SVLEN=50","SVLEN=x"),
                side(true,"N[chr10:120["), side(true,"N[chr10:120]"), side(true,"N[chr10:120[") + side(false,"N[chr2:200[")
        }) reject(HEADER + DEL + bad);
    }

    @Test void preserveExistingFileAndRejectSourceCollision() throws IOException {
        Path vcf = Files.writeString(dir.resolve("variants.vcf"), HEADER);
        Path existing = Files.writeString(dir.resolve("table.tsv"), "existing");
        assertThrows(IOException.class, () -> SvimAsmVcf.summarize(vcf,existing,"Sample","1.0.3"));
        assertThrows(IOException.class, () -> SvimAsmVcf.summarize(vcf,vcf,"Sample","1.0.3"));
        assertEquals("existing", Files.readString(existing));
        assertEquals(HEADER, Files.readString(vcf));
    }
}
