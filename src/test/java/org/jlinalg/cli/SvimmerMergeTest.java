/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.util.BlockCompressedOutputStream;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.CsvSource;
import org.junit.jupiter.params.provider.ValueSource;

import static java.nio.charset.StandardCharsets.UTF_8;
import static org.junit.jupiter.api.Assertions.*;

/** SVIMMER v0.1. The pinned release collapses INV into INS and uses sample SD. */
class SvimmerMergeTest {
    private static final String META = "##fileformat=VCFv4.2\n";
    private static final String HEADER = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";
    private static final String IDS = "##INFO=<ID=MERGED_IDS,Number=.,Type=String,Description=\"List of merged or joined variant IDs.\">\n";
    private static final String SD = "##INFO=<ID=STDDEV_POS,Number=2,Type=Integer,Description=\"Std. dev of begin and end positions.\">\n";
    private static final List<String> ONE = List.of("1");
    private final List<String> warnings = new ArrayList<>();
    @TempDir Path dir;

    private Path output() { return dir.resolve("sites.vcf"); }

    private Path vcf(String name, String rows) throws IOException {
        return Files.writeString(dir.resolve(name + ".vcf"), META + HEADER + rows);
    }

    private static String record(int pos, String id, String info) {
        return "1\t" + pos + "\t" + id + "\tN\t<DEL>\t42\tPASS\t" + info + "\n";
    }

    private static String del(int pos, int end, String id) {
        return record(pos, id, "SVTYPE=DEL;END=" + end);
    }

    private List<String> sites() throws IOException {
        return Files.readAllLines(output()).stream().filter(s -> !s.startsWith("#")).toList();
    }

    @Test void usesFirstHeaderAndFirstRecordAtModalCoordinatesButKeepsEveryId() throws IOException {
        Path first = dir.resolve("first.vcf.gz"), second = dir.resolve("second.vcf.gz");
        String header = META + "##source=étude\n";
        try (var gz = new GZIPOutputStream(Files.newOutputStream(first))) {
            gz.write((header + HEADER + del(20, 21, "a")).getBytes(UTF_8));
        }
        String modal = "1\t22\tb\tA\t<DEL_ALU>\t37\tq10\tSVTYPE=DEL_ALU;END=25;SVSIZE=-55;"
                + "NUM_MERGED_SVS=8;STDDEV_POS=2,5;KEEP\tGT\t0/1\n";
        try (var bgzf = new BlockCompressedOutputStream(second.toFile())) {
            bgzf.write((META + "##source=ignored\n" + HEADER.stripTrailing() + "\tFORMAT\tS\n" + modal
                    + record(22, "c", "SVTYPE=DEL;SVSIZE=-3;SVLEN=-80").stripTrailing() + "\tGT\t1/1\n")
                    .getBytes(UTF_8));
        }
        Path third = vcf("third", record(22, "d", "SVTYPE=DEL;SVLEN=-3"));
        var result = SvimmerMerge.merge(List.of(first, second, third), ONE, output(), 4, 2, true, false, false, warnings);
        assertEquals(new SvimmerMerge.Stats(4, 1, 0), result);
        String expected = header + IDS
                + "##INFO=<ID=NUM_MERGED_SVS,Number=1,Type=Integer,Description=\"Number of merged SVs.\">\n"
                + SD + HEADER + "1\t22\t.\tA\t<DEL_ALU>\t0\t.\tSVTYPE=DEL_ALU;END=25;SVSIZE=-55;KEEP;"
                + "MERGED_IDS=a,b,c,d;NUM_MERGED_SVS=4;STDDEV_POS=1.00,2.00\n";
        assertArrayEquals(expected.getBytes(UTF_8), Files.readAllBytes(output()));
    }

    @ParameterizedTest @CsvSource({
            "DEL_ALU,DEL", "DEL_LINE1,DEL", "ALU,INS", "LINE1,INS", "SVA,INS",
            "DUP,INS", "CNV,INS", "INVDUP,INS", "INV,INS", "TRA,BND", "UNK,UNK"})
    void typeAliasesAffectMatchingButLeaveOriginalInfo(String alias, String canonical) throws IOException {
        String first = "SVTYPE=" + alias + ";END=101";
        String other = "SVTYPE=" + canonical + ";END=" + (canonical.equals("DEL") ? 101 : 600);
        Path input = vcf("in", record(100, "a", first) + record(100, "b", other));
        var result = SvimmerMerge.merge(List.of(input), ONE, output(), 0, 0, false, false, false, warnings);
        assertEquals(new SvimmerMerge.Stats(2, 1, 0), result);
        assertEquals(List.of("1\t100\t.\tN\t<DEL>\t0\t.\t" + first + ";NUM_MERGED_SVS=2;STDDEV_POS=0.00,0.00"), sites());
        assertFalse(Files.readString(output()).contains("MERGED_IDS"));
    }

    @ParameterizedTest @CsvSource({
            "102,112,2,0,1", "101,112,2,1,1", "103,112,2,1,2", "101,113,2,2,2",
            "102,109,2,2,2", "102,109,2,-1,1", "10100,10110,11000,0,1", "10101,10111,11000,0,2"})
    void bothBreakpointsSizeAndTenKilobaseGuard(int pos, int end, int distance, int size, int expected) throws IOException {
        // Repeated first coordinates remove any dependence on the Python set tie breaker.
        Path in = vcf("in", del(100, 110, "a") + del(100, 110, "b") + del(pos, end, "c"));
        var result = SvimmerMerge.merge(List.of(in), ONE, output(), distance, size, false, false, false, warnings);
        assertEquals(expected, result.sites());
        assertEquals(expected, sites().size());
    }

    @Test void matchesNewestEligibleSiteAndSortsAgainAfterFinalization() throws IOException {
        // c matches both earlier deletions. It belongs to b, which moves behind the insertion.
        String rows = del(100, 130, "a") + del(101, 111, "b")
                + record(102, "i", "SVTYPE=INS") + del(103, 120, "c") + del(103, 120, "d");
        Path in = vcf("in", rows);
        SvimmerMerge.merge(List.of(in), ONE, output(), 10, 13, true, false, false, warnings);
        var records = sites();
        assertEquals(3, records.size());
        assertTrue(records.get(0).contains("MERGED_IDS=a;"));
        assertTrue(records.get(1).contains("MERGED_IDS=i;"));
        assertTrue(records.get(2).startsWith("1\t103\t"));
        assertTrue(records.get(2).contains("MERGED_IDS=b,c,d;"));
    }

    @Test void joinKeepsEveryAnchorAndLetsOneQueryExtendBoth() throws IOException {
        Path anchors = vcf("anchors", del(100, 110, "a") + del(102, 112, "b") + del(500, 510, "c"));
        Path other = vcf("query", del(101, 111, "q") + del(104, 114, "r") + del(700, 710, "unused"));
        // r is four bases from a but three from q, which was already joined into a and b.
        var result = SvimmerMerge.merge(List.of(anchors, other), ONE, output(), 3, 0, true, false, true, warnings);
        assertEquals(new SvimmerMerge.Stats(6, 3, 0), result);
        assertTrue(Files.readString(output()).startsWith(META + IDS
                + "##INFO=<ID=NUM_JOINED_SVS,Number=1,Type=Integer,Description=\"Number of joined SVs.\">\n" + SD + HEADER));
        assertEquals(List.of(
                "1\t100\t.\tN\t<DEL>\t0\t.\tSVTYPE=DEL;END=110;MERGED_IDS=a,q,r;NUM_JOINED_SVS=3;STDDEV_POS=2.08,2.08",
                "1\t102\t.\tN\t<DEL>\t0\t.\tSVTYPE=DEL;END=112;MERGED_IDS=b,q,r;NUM_JOINED_SVS=3;STDDEV_POS=1.53,1.53",
                "1\t500\t.\tN\t<DEL>\t0\t.\tSVTYPE=DEL;END=510;MERGED_IDS=c;NUM_JOINED_SVS=1;STDDEV_POS=0.00,0.00"), sites());
    }

    @Test void respectsRequestedOrderAndReportsMissingContig() throws IOException {
        Path in = vcf("in", del(40, 41, "a") + "2\t40\tb\tA\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=41\n"
                + "X\t40\tc\tA\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=41\n");
        var result = SvimmerMerge.merge(List.of(in), List.of("X", "Y", "1"), output(), 200, 100, false, false, false, warnings);
        assertEquals(new SvimmerMerge.Stats(2, 2, 0), result);
        assertEquals(List.of("X", "1"), sites().stream().map(s -> s.split("\t")[0]).toList());
        assertFalse(warnings.isEmpty());
    }

    @Test void keepsPointDeletionsWithoutLengthAndSeparatesDistinctTypes() throws IOException {
        Path in = vcf("in", record(13, "a", "SVTYPE=DEL") + record(13, "b", "SVTYPE=INS"));
        var result = SvimmerMerge.merge(List.of(in), ONE, output(), 200, 100, true, false, false, warnings);
        assertEquals(new SvimmerMerge.Stats(2, 2, 0), result);
        assertTrue(sites().get(0).contains("MERGED_IDS=a;"));
        assertTrue(sites().get(1).contains("MERGED_IDS=b;"));
    }

    @Test void ignoreTypesStillCalculatesDeletionEndpoints() throws IOException {
        Path in = vcf("in", del(40, 41, "a") + record(40, "b", "SVTYPE=OTHER") + record(40, "c", "."));
        var result = SvimmerMerge.merge(List.of(in), ONE, output(), 0, 0, true, true, false, warnings);
        assertEquals(new SvimmerMerge.Stats(3, 2, 0), result);
        assertTrue(sites().get(0).contains("MERGED_IDS=b,c;"));
    }

    @ParameterizedTest @ValueSource(strings = {".", "SVTYPE=OTHER", "SVTYPE=DEL;END=39",
            "SVTYPE=DEL;END=abc", "SVTYPE=DEL;SVSIZE=oops", "SVTYPE=DEL;SVLEN=x"})
    void failsClosedOnBadSelectedRecord(String info) throws IOException {
        Path in = vcf("bad", del(10, 11, "ok") + record(40, "bad", info));
        assertThrows(IOException.class,
                () -> SvimmerMerge.merge(List.of(in), ONE, output(), 200, 100, false, false, false, warnings));
        assertFalse(Files.exists(output()));
    }

    @Test void neverReplacesExistingReport() throws IOException {
        Path in = vcf("in", del(100, 101, "a"));
        Files.writeString(output(), "preserve");
        assertThrows(IOException.class,
                () -> SvimmerMerge.merge(List.of(in), ONE, output(), 200, 100, false, false, false, warnings));
        assertEquals("preserve", Files.readString(output()));
    }
}
