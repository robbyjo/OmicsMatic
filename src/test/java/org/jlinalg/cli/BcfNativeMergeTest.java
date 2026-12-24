/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.util.BlockCompressedInputStream;
import htsjdk.tribble.readers.TabixReader;
import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;

import static htsjdk.samtools.util.BlockCompressedInputStream.FileTermination.HAS_TERMINATOR_BLOCK;
import static java.nio.charset.StandardCharsets.UTF_8;
import static org.junit.jupiter.api.Assertions.*;

class BcfNativeMergeTest {
    private static final String HEADER = "##fileformat=VCFv4.2\n##reference=GRCh38\n##contig=<ID=1,length=248956422>\n";
    private static final String COLUMNS = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO";
    private static final String GENOTYPES = HEADER
            + "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n" + COLUMNS + "\tFORMAT\t";
    @TempDir Path root;

    private static String row(int pos, String alt, String calls) {
        return "1\t" + pos + "\t.\tA\t" + alt + "\t.\tPASS\t.\tGT\t" + calls + "\n";
    }

    private void inputs(String sampleNames, String first, String second) throws IOException {
        Files.writeString(root.resolve("one.vcf"), GENOTYPES + sampleNames + "\n" + first);
        try (var gzip = new GZIPOutputStream(Files.newOutputStream(root.resolve("two.vcf.gz")))) {
            gzip.write((GENOTYPES + "A\n" + second).getBytes(UTF_8));
        }
        Files.writeString(root.resolve("paths.txt"), "one.vcf\ntwo.vcf.gz\n");
    }

    private void example() throws IOException {
        inputs("Z\tM", row(10, "C", "0|1\t./1") + row(20, "T", "1/1\t0/0") + row(30, "G", "1|0\t./."),
                row(10, "G", "1|.") + row(30, "G", "0/1") + row(40, "C", "1/1"));
    }

    private List<String> args(String sites) {
        return new ArrayList<>(List.of("--method", "merge", "--engine", "native", "--version", "1.9",
                "--inputs", root.resolve("paths.txt").toString(), "--sites", sites,
                "--out", root.resolve("out").toString(), "--build", "GRCh38"));
    }

    private void invoke(List<String> args, int expected) {
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log, true, UTF_8)) {
            int code = BcfStudyCli.run(args.toArray(String[]::new), stream, stream);
            assertEquals(expected, code, () -> args + "\n" + log.toString(UTF_8));
        }
    }

    private void reject(List<String> args) {
        invoke(args, 2);
        assertFalse(Files.exists(root.resolve("out/variants.vcf.gz")));
    }

    private List<String> rows(int count) throws IOException {
        Path out = root.resolve("out"), data = out.resolve("variants.vcf.gz");
        assertEquals(Integer.toString(count), Files.readString(out.resolve("variant-count.txt")).strip());
        assertEquals(HAS_TERMINATOR_BLOCK, BlockCompressedInputStream.checkTermination(data));
        assertTrue(Files.size(out.resolve("variants.vcf.gz.tbi")) > 0);
        try (var in = new BlockCompressedInputStream(data)) {
            List<String> lines = new String(in.readAllBytes(), UTF_8).lines()
                    .filter(line -> !line.startsWith("##")).toList();
            assertEquals(COLUMNS + "\tFORMAT\tZ\tM\tA", lines.get(0));
            assertEquals(count + 1, lines.size());
            return lines.subList(1, lines.size());
        }
    }

    private static void record(String line, String alt, String ac, int an, String... calls) {
        String[] fields = line.split("\t", -1);
        assertEquals(alt, fields[4]);
        assertEquals("PASS", fields[6]);
        List<String> info = Arrays.asList(fields[7].split(";"));
        assertTrue(info.contains("AC=" + ac), line);
        assertTrue(info.contains("AN=" + an), line);
        assertEquals("GT", fields[8]);
        assertArrayEquals(calls, Arrays.copyOfRange(fields, 9, fields.length));
    }

    @Test void unionRemapsAltIndexesAndPreservesPhasingAndPartialAlleles() throws IOException {
        example();
        var args = args("union");
        invoke(args, 0);
        var rows = rows(4);
        assertEquals(List.of("10", "20", "30", "40"), rows.stream().map(r -> r.split("\t")[1]).toList());
        record(rows.get(0), "C,G", "2,1", 4, "0|1", "./1", "2|.");
        record(rows.get(1), "T", "2", 4, "1/1", "0/0", "./.");
        record(rows.get(2), "G", "2", 4, "1|0", "./.", "0/1");
        record(rows.get(3), "C", "2", 2, "./.", "./.", "1/1");
        Path data = root.resolve("out/variants.vcf.gz");
        try (var in = new TabixReader(data.toString())) {
            var hits = in.query("1", 9, 10);
            assertEquals(rows.get(0), hits.next());
            assertNull(hits.next());
        }
        byte[] before = Files.readAllBytes(data);
        invoke(args, 2);
        assertArrayEquals(before, Files.readAllBytes(data));
    }

    @Test void countOnlyCompleteDiploidCallsInHeterozygosity() throws IOException {
        inputs("Z\tM", row(10, "C", "0|1\t./1") + row(20, "G", "1/1\t./."),
                row(10, "C", "1") + row(20, "G", "0"));
        invoke(args("union"), 0);
        var metrics = Files.readAllLines(root.resolve("out/heterozygosity.tsv"));
        assertEquals(List.of("Z\t2\t1\t0.5\t0\t0\t0", "M\t0\t0\tNA\t0\t1\t1", "A\t0\t0\tNA\t2\t0\t0"),
                metrics.subList(1, metrics.size()));
    }

    @Test void sharedRequiresBothAllelesAndEveryCohort() throws IOException {
        example();
        invoke(args("exact-shared"), 0);
        String shared = rows(1).get(0);
        assertEquals("30", shared.split("\t")[1]);
        record(shared, "G", "2", 4, "1|0", "./.", "0/1");
    }

    @Test void emptyIntersectionIsAnIndexedHeaderWithWarning() throws IOException {
        inputs("Z\tM", row(10, "C", "1/1\t0/0"), row(10, "G", "0/1"));
        invoke(args("exact-shared"), 0);
        assertTrue(rows(0).isEmpty());
        assertFalse(Files.readString(root.resolve("out/WARNINGS.md")).isBlank());
    }

    private List<String> annotation(String variants) throws IOException {
        Path panel = Files.writeString(root.resolve("panel.vcf"), HEADER + COLUMNS + "\n" + variants);
        var args = args("union");
        args.addAll(List.of("--dbsnp", panel.toString(), "--dbsnp-release", "142"));
        return args;
    }

    @Test void dbsnpFollowsMergedAlleleOrderAndLeavesUnmatchedSlotsMissing() throws IOException {
        example();
        invoke(annotation("1\t10\trs101\tA\tG\t.\tPASS\t.\n1\t30\trs103\tA\tG\t.\tPASS\t.\n"), 0);
        var rows = rows(4);
        assertTrue(Arrays.asList(rows.get(0).split("\t")[7].split(";")).contains("DBSNP=.,rs101"));
        assertTrue(Arrays.asList(rows.get(2).split("\t")[7].split(";")).contains("DBSNP=rs103"));
    }

    @Test void duplicateAnnotationAlleleIsAmbiguous() throws IOException {
        example();
        reject(annotation("1\t10\trs101\tA\tG\t.\tPASS\t.\n1\t10\trs102\tA\tG\t.\tPASS\t.\n"));
    }

    @Test void rejectDuplicateSamplesAcrossCohorts() throws IOException {
        inputs("A", row(10, "C", "0/1"), row(10, "C", "0/0"));
        reject(args("union"));
    }

    @ParameterizedTest
    @ValueSource(ints = {9, 10})
    void rejectOutOfOrderOrRepeatedCoordinatesEvenIfNotShared(int second) throws IOException {
        inputs("Z", row(10, "C", "1/1") + row(second, "G", "0/1"), row(3, "G", "1/1"));
        reject(args("exact-shared"));
    }

    @ParameterizedTest
    @ValueSource(strings = {"0/2", "2", "0/", "/1", "x|1", "0//1", "1/-1"})
    void rejectMalformedOrOutOfRangeCalls(String gt) throws IOException {
        inputs("Z", row(10, "C", gt), row(10, "G", "0/1"));
        reject(args("union"));
    }

    @Test void altPermutationIsSharedAndRecodedByAllele() throws IOException {
        inputs("Z\tM", row(10, "C,G", "1/2\t2|0"), row(10, "G,C", "2|1"));
        invoke(args("exact-shared"), 0);
        record(rows(1).get(0), "C,G", "2,3", 6, "1/2", "2|0", "1|2");
    }

    @Test void oneCohortCountsOnlyObservedAltAndRejectsBuildConflict() throws IOException {
        inputs("Z\tM", row(10, "AC,G", "2/.\t0/0") + row(20, "C", "./.\t./."), row(10,"A","0/1"));
        var opts = new ArrayList<>(List.of("--method","summarize","--version","1.9","--input",
                root.resolve("one.vcf").toString(),"--out",root.resolve("out").toString(),"--build","GRCh37"));
        reject(opts);
        opts.set(opts.size()-1,"GRCh38");
        invoke(opts,0);
        assertEquals("2\t1\t1\t0\t0\t0\t1\t1\t1",
                Files.readAllLines(root.resolve("out/variant-counts.tsv")).get(1));
    }

    @Test void requireExplicitBuild() throws IOException {
        example();
        var args = args("union");
        args.subList(args.indexOf("--build"), args.size()).clear();
        reject(args);
    }

    @Test void rejectUnknownVersion() throws IOException {
        example();
        var args = args("union");
        args.set(args.indexOf("--version") + 1, "1.999");
        reject(args);
    }

    @Test void rejectExternalExecutableInNativeMode() throws IOException {
        example();
        var args = args("union");
        args.addAll(List.of("--executable", root.resolve("absent").toString()));
        reject(args);
    }
}
