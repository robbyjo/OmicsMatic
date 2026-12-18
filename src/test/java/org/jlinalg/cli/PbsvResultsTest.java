/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import java.io.IOException;
import java.nio.file.*;
import java.util.stream.Stream;
import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.MethodSource;
import org.junit.jupiter.params.provider.ValueSource;

class PbsvResultsTest {
    @TempDir Path dir;
    private Path vcf, fai, table;
    private static final String FAI = "chr1\t16000\t6\t60\t61\nchr2\t800\t16279\t60\t61\n";
    private static final String FORMAT = "##fileformat=VCFv4.2\n";
    private static final String SOURCE = "##source=pbsv 2.8.0 (commit SL-release-10.2.0-8-g20b8f57)\n";
    private static final String CONTIGS = "##contig=<ID=chr1,length=16000>\n##contig=<ID=chr2,length=800>\n";
    private static final String NAMES = "CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tTEST";
    private static final String HEADER = FORMAT + SOURCE + CONTIGS + "#" + NAMES + "\n";
    private static final String TSV = NAMES + "\tSVTYPE\tEND\tSVLEN\tGT\tDP\tAD\n";
    private static final String DEL = "chr1\t4000\tpbsv.DEL.0\tG" + "A".repeat(90)
            + "\tG\t.\tPASS\tSVTYPE=DEL;END=4090;SVLEN=-90\tGT:AD:DP:SAC\t0/1:8,16:24:4,4,8,8";
    private static final String SYMBOL = "chr2\t60\tpbsv.DUP.2\tN\t<DUP:TANDEM>\t3.5\tLowDepth;NearGap\t"
            + "IMPRECISE;SVLEN=59;SVTYPE=DUP;END=119\tGT:DP:AD\t1|0:3:1,2";
    private static final String BND = "chr1\t10\tpbsv.BND.3\tC\t%s\t.\tPASS\tSVTYPE=BND;MATEID=other\tGT\t./.";

    @BeforeEach void setup() throws IOException {
        fai = Files.writeString(dir.resolve("ref.fa.fai"), FAI);
        vcf = dir.resolve("calls.vcf");
        table = dir.resolve("calls.tsv");
    }

    private long audit(String data) throws IOException {
        Files.writeString(vcf, data);
        return PbsvResults.audit(vcf, fai, "TEST", table);
    }

    private void reject(String data) throws IOException {
        assertThrows(IOException.class, () -> audit(data));
        assertFalse(Files.exists(table));
        assertEquals(data, Files.readString(vcf));
        try (var files = Files.list(dir)) {
            assertFalse(files.anyMatch(f -> f.getFileName().toString().startsWith(".pbsv-")));
        }
    }

    @ParameterizedTest
    @ValueSource(strings = {"2.8.0 (commit SL-release-10.2.0-8-g20b8f57)",
            "2.9.0 (commit v2.9.0-2-gce1559a)", "2.11.0"})
    void preservesRawCallsAndReportsDecodedFieldsInOrder(String version) throws IOException {
        String input = HEADER.replace(SOURCE, "##fileDate=20261217\n##source=pbsv " + version
                + "\n##PG=\"pbsv call --hifi -j 1 test.fa newer.svsig.gz newer.vcf\"\n")
                + DEL + "\n" + SYMBOL + "\n";
        assertEquals(2L, audit(input));
        assertEquals(input, Files.readString(vcf));
        assertEquals(TSV + DEL + "\tDEL\t4090\t-90\t0/1\t24\t8,16\n"
                + SYMBOL + "\tDUP\t119\t59\t1|0\t3\t1,2\n", Files.readString(table));
    }

    @Test void noCallsIsValidOnlyAfterTheHeaderCheck() throws IOException {
        assertEquals(0, audit(HEADER));
        assertEquals(TSV, Files.readString(table));
    }

    @Test void handlesHaploidAndMissingDepths() throws IOException {
        String row = "chr2\t800\t.\tT\t<INS:ME:ALU>\t.\t.\tSVTYPE=INS;SVLEN=.\tGT:AD:DP\t1:.:.";
        assertEquals(1, audit(HEADER + row + "\n"));
        assertEquals(TSV + row + "\tINS\t.\t.\t1\t.\t.\n", Files.readString(table));
    }

    @Test void allowsMultipleAllelesAndPreservesPerAlleleSizes() throws IOException {
        String row = "chr2\t1\t.\tA\tAC,ACT\t80\tPASS\tSVTYPE=INS;SVLEN=1,2\tGT:AD\t1/2:0,4,3";
        assertEquals(1, audit(HEADER + row + "\n"));
        assertEquals(TSV + row + "\tINS\t.\t1,2\t1/2\t.\t0,4,3\n", Files.readString(table));
    }

    @Test void doesNotOverwriteExistingResults() throws IOException {
        Files.writeString(table, "mine");
        assertThrows(FileAlreadyExistsException.class, () -> audit(HEADER + DEL + "\n"));
        assertEquals("mine", Files.readString(table));
    }

    @ParameterizedTest
    @ValueSource(strings = {"C[chr2:800[", "C]chr2:800]", "[chr2:800[C", "]chr2:800]C"})
    void handlesAllFourBreakendOrientations(String alt) throws IOException {
        String row = BND.formatted(alt);
        assertEquals(1, audit(HEADER + row + "\n"));
        assertEquals(TSV + row + "\tBND\t.\t.\t./.\t.\t.\n", Files.readString(table));
    }

    @ParameterizedTest
    @ValueSource(strings = {"C[chr3:10[", "C]chr2:0]", "[chr2:801[C", "]chr2:80[C", "C[chr2:80[C",
            "[chr2:8[", "C[chr2:8", "C", "<DEL>"})
    void rejectsInvalidBreakends(String alt) throws IOException {
        reject(HEADER + BND.formatted(alt) + "\n");
    }

    static Stream<String> invalidFiles() {
        return Stream.of("", HEADER.stripTrailing(), HEADER + DEL, HEADER + "\n",
                HEADER.replace(FORMAT, ""), HEADER.replace(FORMAT, FORMAT + FORMAT),
                HEADER.replace("VCFv4.2", "VCFv3.3"), HEADER.replace(SOURCE, ""),
                HEADER.replace(SOURCE, SOURCE + SOURCE), HEADER.replace("2.8.0", "2.8.1"),
                HEADER.replace("pbsv ", "other "), HEADER.replace(CONTIGS, ""),
                HEADER.replace(CONTIGS, CONTIGS + CONTIGS), HEADER.replace("16000", "16001"),
                HEADER.replace("chr1", "chr4"), HEADER.replace("length=800", "length=NaN"),
                HEADER.replace("#" + NAMES + "\n", ""), HEADER.replace("TEST", "other"),
                HEADER.replace("TEST", "TEST\tsecond"), HEADER.replace("QUAL", "loc"),
                HEADER + "#" + NAMES + "\n", HEADER + DEL + "\tGT\n");
    }

    @ParameterizedTest
    @MethodSource("invalidFiles")
    void rejectsDamagedOrMismatchedInputs(String data) throws IOException {
        reject(data);
    }

    @ParameterizedTest
    @ValueSource(strings = {"", "chr1\t16000\n", "chr1\t16000\t6\t60\t61\n", FAI + FAI,
            "chr1\tbad\t6\t60\t61\n"})
    void rejectsBadReferenceIndexes(String index) throws IOException {
        Files.writeString(fai, index);
        reject(HEADER);
    }

    static Stream<String> invalidCalls() {
        return Stream.of(DEL.replace("chr1", "missing"), DEL.replace("4000", "0"),
                DEL.replace("4000", "16001"), DEL.replace("4000", "15999"),
                DEL.replace("4000", "1.5"), DEL.replace("4000", "2147483648"),
                DEL.replace("4000", ""), DEL.replace("pbsv.DEL.0", "two words"),
                DEL.replace("GAA", "G.A"), DEL.replace("\tG\t", "\t.\t"),
                SYMBOL.replace("<DUP:TANDEM>", "<INV>"), SYMBOL.replace("3.5", "NaN"),
                SYMBOL.replace("3.5", "-2"), SYMBOL.replace("3.5", "1E309"),
                SYMBOL.replace("LowDepth", "PASS"), SYMBOL.replace("LowDepth", ""),
                DEL.replace("SVTYPE=DEL;", ""), DEL.replace("SVTYPE=DEL", "SVTYPE=OTHER"),
                DEL.replace("SVTYPE=DEL", "SVTYPE=DEL;SVTYPE=DEL"), DEL.replace("4090", "3999"),
                DEL.replace("4090", "16001"), DEL.replace("4090", ".1"),
                DEL.replace("-90", "--90"), DEL.replace("-90", "90,90"),
                DEL.replace("-90", ""), DEL.replace("DP:SAC", "DP:DP"),
                DEL.replace("GT:AD", "AD:GT"), DEL.replace("0/1", "0/2"),
                DEL.replace("0/1", "-1/0"), DEL.replace("0/1", "0/1/1"),
                DEL.replace("0/1", "0/"), DEL.replace("0/1", "0||1"),
                DEL.replace(":24:", ":-1:"), DEL.replace(":24:", ":24.5:"),
                DEL.replace(":24:", "::"), DEL.replace("8,16", "8"),
                DEL.replace("8,16", "-1,3"), DEL.replace("4,4,8,8", "4,4,8"),
                DEL.replace(":4,4,8,8", ""), DEL.replace("4,4,8,8", "4,4,8,"));
    }

    @ParameterizedTest
    @MethodSource("invalidCalls")
    void aBadSecondCallWithholdsTheEntireTable(String bad) throws IOException {
        reject(HEADER + SYMBOL + "\n" + bad + "\n");
    }
}
