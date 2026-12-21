/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class RefGeneRegionsTest {
    @TempDir Path dir;
    private static final String INPUT = "id\tbuild\tchrom\tstart\tend\n";
    private static final String HEADER = "id\tbuild\tchrom\tstart\tend\tfunction\tgenes\tleft_genes"
            + "\tleft_distance\tright_genes\tright_distance\tcoding_or_splice";

    // One-based exons 1101..1200 and 1301..1400. Coding sequence starts at 1121 and ends at 1379.
    private static final String PLUS = "585\tNM_000001\tchr1\t+\t1100\t1400\t1120\t1379\t2"
            + "\t1100,1300,\t1200,1400,\t0\tZETA\tcmpl\tcmpl\t0,2,\n";
    private static final String MINUS = "585\tNM_000002\tchr1\t-\t1100\t1400\t1120\t1379\t2"
            + "\t1100,1300,\t1200,1400,\t0\tALPHA\tcmpl\tcmpl\t1,0,\n";
    private static final String NONCODING = "585\tNR_000003\tchr1\t+\t1100\t1400\t1400\t1400\t2"
            + "\t1100,1300,\t1200,1400,\t0\tNCR\tnone\tnone\t-1,-1,\n";

    private Path invoke(int code, String ref, String data, String... options) throws IOException {
        Path folder = Files.createTempDirectory(dir, "case-");
        Path genes = folder.resolve("refGene.txt"), input = folder.resolve("input.tsv");
        Path out = folder.resolve("result");
        if (ref != null) Files.writeString(genes, ref);
        if (data != null) Files.writeString(input, INPUT + data);
        var args = new ArrayList<>(List.of("annotate", "--build", "GRCh38", "--refgene", genes.toString(),
                "--input", input.toString(), "--out", out.toString()));
        args.addAll(List.of(options));
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log, true, StandardCharsets.UTF_8)) {
            int status = RefGeneRegions.run(args.toArray(String[]::new), stream, stream);
            assertEquals(code, status, () -> log.toString(StandardCharsets.UTF_8));
        }
        if (code != 0) {
            String marker = code == 3 ? "SKIP3" : "FAIL2";
            assertTrue(log.toString(StandardCharsets.UTF_8).contains(marker));
            assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(marker));
            assertTrue(Files.readString(out.resolve("analysis-status.json")).contains("\"exit_code\":" + code));
            try (var files = Files.walk(out)) {
                assertFalse(files.anyMatch(p -> p.toString().endsWith(".tsv")));
            }
        }
        return out;
    }

    private static String site(int start, int end) {
        return "v" + start + "\tGRCh38\tchr1\t" + start + "\t" + end + "\n";
    }

    private Map<Integer,String[]> annotate(String ref, String data, String... options) throws IOException {
        var lines = Files.readAllLines(invoke(0, ref, data, options).resolve("regions.tsv"));
        assertEquals(HEADER, lines.get(0));
        assertEquals(data.lines().count(), lines.size() - 1);
        var byStart = new LinkedHashMap<Integer,String[]>();
        for (String line : lines.subList(1, lines.size())) {
            String[] fields = line.split("\t", -1);
            assertEquals(12, fields.length);
            int start = Integer.parseInt(fields[3]);
            assertEquals("v" + start, fields[0]);
            assertEquals("GRCh38", fields[1]);
            assertEquals("1", fields[2]);
            assertNull(byStart.put(start, fields));
        }
        return byStart;
    }

    private Map<Integer,String[]> points(String ref, int... positions) throws IOException {
        var data = new StringBuilder();
        for (int pos : positions) data.append(site(pos, pos));
        return annotate(ref, data.toString());
    }

    private static void expect(Map<Integer,String[]> rows, String function, String genes, int... positions) {
        for (int pos : positions) {
            String[] row = rows.get(pos);
            String hint = "Position " + pos;
            assertNotNull(row, hint);
            assertEquals(function, row[5], hint);
            assertEquals(genes, row[6], hint);
            assertEquals(Set.of("exonic", "splicing", "exonic;splicing").contains(function) ? "1" : "0",
                    row[11], hint);
        }
    }

    @Test void convertsBothExonBoundariesAndUsesInclusiveDefaultWindows() throws IOException {
        var plus = points(PLUS, 100, 101, 1100, 1101, 1120, 1121, 1200, 1201, 1202, 1203,
                1298, 1299, 1300, 1301, 1379, 1380, 1400, 1401, 2400, 2401);
        expect(plus, "intergenic", ".", 100, 2401);
        expect(plus, "upstream", "ZETA", 101, 1100);
        expect(plus, "UTR5", "ZETA", 1101, 1120);
        expect(plus, "exonic", "ZETA", 1121, 1200, 1301, 1379);
        expect(plus, "splicing", "ZETA", 1201, 1202, 1299, 1300);
        expect(plus, "intronic", "ZETA", 1203, 1298);
        expect(plus, "UTR3", "ZETA", 1380, 1400);
        expect(plus, "downstream", "ZETA", 1401, 2400);
        var minus = points(MINUS, 1100, 1101, 1400, 1401);
        expect(minus, "downstream", "ALPHA", 1100);
        expect(minus, "UTR3", "ALPHA", 1101);
        expect(minus, "UTR5", "ALPHA", 1400);
        expect(minus, "upstream", "ALPHA", 1401);
    }

    @Test void keepsTiesOnCoincidentSpansAndSuppressesLowerPriorityCalls() throws IOException {
        String longer = PLUS.replace("NM_000001", "NM_000004").replace("1200,", "1203,")
                .replace("ZETA", "BETA");
        var rows = points(PLUS + MINUS + longer, 1100, 1110, 1199, 1201, 1203, 1204);
        expect(rows, "upstream;downstream", "ALPHA;BETA;ZETA", 1100);
        expect(rows, "UTR5;UTR3", "ALPHA;BETA;ZETA", 1110);
        expect(rows, "exonic", "ALPHA;BETA;ZETA", 1199);
        expect(rows, "exonic;splicing", "ALPHA;BETA;ZETA", 1201);
        expect(rows, "exonic", "BETA", 1203);
        expect(rows, "splicing", "BETA", 1204);
    }

    @Test void noncodingGeneAndNoncodingIsoformAreDistinct() throws IOException {
        var rows = points(NONCODING + PLUS, 1101, 1200, 1201, 1203);
        expect(rows, "ncRNA_exonic", "NCR", 1101);
        expect(rows, "exonic", "ZETA", 1200);
        expect(rows, "splicing", "ZETA", 1201);
        expect(rows, "ncRNA_intronic", "NCR", 1203);
        expect(points(NONCODING, 1300), "ncRNA_splicing", "NCR", 1300);
        var isoform = points(NONCODING.replace("NCR", "ZETA") + PLUS, 1101, 1203);
        expect(isoform, "UTR5", "ZETA", 1101);
        expect(isoform, "intronic", "ZETA", 1203);
    }

    @Test void customWindowsUseEveryBaseOfAnInclusiveInterval() throws IOException {
        var rows = annotate(PLUS, site(1085, 1097) + site(1086, 1098) + site(1119, 1121)
                + site(1203, 1297) + site(1204, 1298), "--near", "3", "--splice", "3");
        expect(rows, "intergenic", ".", 1085);
        expect(rows, "upstream", "ZETA", 1086);
        expect(rows, "exonic", "ZETA", 1119);
        expect(rows, "splicing", "ZETA", 1203, 1204);
        assertEquals("1121", rows.get(1119)[4]);
    }

    @Test void zeroWindowsAndIntergenicFlanksUseGenomicDirectionAndRetainTies() throws IOException {
        String right = "585\tNM_000005\tchr1\t-\t1500\t1640\t1510\t1630\t1\t1500,\t1640,"
                + "\t0\tRIGHT\tcmpl\tcmpl\t0,\n";
        var rows = annotate(PLUS + MINUS + right, site(1100, 1100) + site(1201, 1201)
                + site(1401, 1403) + site(1641, 1641), "--near", "0", "--splice", "0");
        expect(rows, "intronic", "ALPHA;ZETA", 1201);
        expect(rows, "intergenic", ".", 1100, 1401, 1641);
        assertArrayEquals(new String[]{".", ".", "ALPHA;ZETA", "1"}, Arrays.copyOfRange(rows.get(1100), 7, 11));
        assertArrayEquals(new String[]{"ALPHA;ZETA", "1", "RIGHT", "98"}, Arrays.copyOfRange(rows.get(1401), 7, 11));
        assertArrayEquals(new String[]{"RIGHT", "1", ".", "."}, Arrays.copyOfRange(rows.get(1641), 7, 11));
    }

    @Test void missingInputsSkipAndBadReferencesFail() throws IOException {
        String query = site(1121, 1121);
        invoke(3, null, query);
        invoke(3, PLUS, null);
        invoke(2, PLUS.replace("1100,1300,", "1100,"), query);
        invoke(2, PLUS.replace("1100,1300,", "1100,1199,"), query);
        invoke(2, PLUS.replace("\t+\t", "\t?\t"), query);
    }

    @Test void lateBadQueriesDiscardEarlierAnnotations() throws IOException {
        String valid = site(1121, 1121);
        for (String bad : List.of(valid, site(0, 2), site(1300, 1299), site(1122, 1122).replace("38", "37")))
            invoke(2, PLUS, valid + bad);
    }
}
