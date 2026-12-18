/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.Map;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import static org.junit.jupiter.api.Assertions.*;

class ClapEnrichmentTest {
    private static final String NATIVE = "chrom\tstart\tend\tgene\treads\n";
    private static final String GEO = "chrom\tstart\tend\twindow_label\tscore\tstrand\tnum_overlap"
            + "\tbp_covered\tlength\tcoverage_fraction\n";
    @TempDir Path dir;
    private final List<String> warnings = new ArrayList<>();

    private List<Path> samples(String header, String body) throws IOException {
        List<Path> files = new ArrayList<>();
        for (int i = 0; i < 8; i++)
            files.add(Files.writeString(dir.resolve("sample" + i + ".tsv"), header + body));
        return files;
    }

    private List<String> result(String name) throws IOException {
        return Files.readAllLines(dir.resolve(name + ".tsv"));
    }

    private void invalid(List<Path> files) {
        assertThrows(IOException.class, () -> ClapEnrichment.run(files, dir, warnings));
        assertFalse(Files.exists(dir.resolve("size-factors.tsv")));
        assertFalse(Files.exists(dir.resolve("enrichment.tsv")));
    }

    @Test void combinesGzipAndPlainPreservesSuffixesAndUsesOverlaps() throws IOException {
        String body = "I\t12\t112\tfoo_win2_win1\t0\t-\t7\t50\t100\t0.5000000\n"
                + "I\t112\t115\tfoo_win2_win2\t0\t-\t3\t1\t3\t0.3333333\n"
                + "I\t17\t19\tfoo_win1\t0\t+\t0\t0\t2\t0.0000000\n";
        var files = samples(GEO, body);
        Path gzip = dir.resolve("ip.tsv.gz");
        try (var out = new GZIPOutputStream(Files.newOutputStream(gzip))) {
            out.write((GEO + body).getBytes(StandardCharsets.UTF_8));
        }
        files.set(7, gzip);
        var totals = ClapEnrichment.run(files, dir, warnings);
        assertEquals(Map.of("windows", 3L, "output_rows", 2L, "passes", 0L), totals);
        var output = result("enrichment");
        assertEquals("gene\tntinput1_count\tntinput2_count\tFinput1_count\tFinput2_count\tntip1_count\t"
                + "ntip2_count\tFip1_count\tFip2_count\tnt1_enrich\tnt2_enrich\tF1_enrich\tF2_enrich\t"
                + "ratio_F_nt\treproducibility\tfinal_score\tpasses", output.get(0));
        assertEquals("foo_win2" + "\t10".repeat(8) + "\t1.0".repeat(7) + "\tfalse", output.get(1));
        assertEquals("foo" + "\t0".repeat(8) + "\t1.0".repeat(7) + "\tfalse", output.get(2));
        assertTrue(warnings.stream().anyMatch(s -> s.contains("filtered gene set")));
        assertTrue(warnings.stream().anyMatch(s -> s.contains("total-read")));
    }

    @Test void pairwiseLogMedianWithEvenGeneCount() throws IOException {
        var files = samples(NATIVE, "I\t0\t100\tA\t1\nI\t100\t200\tB\t1\nI\t200\t300\tC\t1\nI\t300\t400\tD\t1\n");
        Files.writeString(files.get(4), NATIVE + "I\t0\t100\tA\t0\nI\t100\t200\tB\t1\n"
                + "I\t200\t300\tC\t7\nI\t300\t400\tD\t15\n");
        ClapEnrichment.run(files, dir, warnings);
        var factors = result("size-factors");
        assertEquals("pair\tinput_factor\tip_factor", factors.get(0));
        String[] nt = factors.get(1).split("\t");
        assertEquals("nt1", nt[0]);
        assertEquals(1 / Math.sqrt(2), Double.parseDouble(nt[1]), 1e-14);
        assertEquals(Math.sqrt(2), Double.parseDouble(nt[2]), 1e-14);
        assertEquals(List.of("nt2\t1.0\t1.0", "F1\t1.0\t1.0", "F2\t1.0\t1.0"), factors.subList(2, 5));
        var output = result("enrichment");
        double[] expected = {0.25, 0.5, 2, 4};
        for (int i = 0; i < expected.length; i++) {
            var row = output.get(i + 1).split("\t");
            assertEquals(expected[i], Double.parseDouble(row[9]), 1e-14);
            assertEquals(1, Double.parseDouble(row[10]));
            assertEquals(2 / (1 + expected[i]), Double.parseDouble(row[13]), 1e-14);
        }
    }

    @Test void strictRatioAndReproducibilityUseAllGenes() throws IOException {
        String neutral = "I\t0\t9\tA\t0\nI\t9\t31\tB\t0\nI\t31\t39\tC\t0\nI\t39\t90\tD\t0\n";
        String baseline = "I\t90\t99\tE_win7\t0\nI\t99\t100\tF\t0\nI\t100\t120\tG\t0\n";
        var files = samples(NATIVE, neutral + baseline);
        Files.writeString(files.get(6), NATIVE + neutral + "I\t90\t99\tE_win7\t1\nI\t99\t100\tF\t3\nI\t100\t120\tG\t3\n");
        Files.writeString(files.get(7), NATIVE + neutral + "I\t90\t99\tE_win7\t1\nI\t99\t100\tF\t4\nI\t100\t120\tG\t8\n");
        assertEquals(1L, ClapEnrichment.run(files, dir, warnings).get("passes"));
        var output = result("enrichment");
        assertTrue(output.get(5).startsWith("E_win7\t"));
        assertTrue(output.get(5).endsWith("\t2.0\t1.0\t2.0\tfalse"));
        String[] row = output.get(6).split("\t");
        double concordance = 1 - Math.log(1.25) / Math.log(2);
        assertEquals(4.5, Double.parseDouble(row[13]));
        assertEquals(concordance, Double.parseDouble(row[14]), 1e-14);
        assertEquals(4.5 * concordance, Double.parseDouble(row[15]), 1e-14);
        assertEquals("true", row[16]);
        assertTrue(output.get(7).endsWith("\t6.5\t0.0\t0.0\tfalse"));
    }

    @Test void scoreIsProductOfBothReplicateConcordances() throws IOException {
        String neutral = "V\t0\t1\tA\t0\nV\t1\t2\tB\t0\n";
        var files = samples(NATIVE, neutral + "V\t2\t3\tC\t0\n");
        int[] ip = {3, 4, 15, 19};
        for (int i = 0; i < ip.length; i++)
            Files.writeString(files.get(i + 4), NATIVE + neutral + "V\t2\t3\tC\t" + ip[i] + "\n");
        ClapEnrichment.run(files, dir, warnings);
        String[] row = result("enrichment").get(3).split("\t");
        double concordance = 1 - Math.log(1.25) / Math.log(2);
        assertEquals(4, Double.parseDouble(row[13]));
        assertEquals(concordance * concordance, Double.parseDouble(row[14]), 1e-14);
        assertEquals("false", row[16]);
    }

    @Test void rejectsRowDisagreementOrDifferentLengths() throws IOException {
        String body = "I\t1\t10\tX\t0\n";
        var files = samples(NATIVE, body);
        invalid(files.subList(0, 7));
        for (String value : List.of(GEO, NATIVE, NATIVE + body + body,
                NATIVE + "I\t1\t10\tY\t0\n", NATIVE + "I\t1\t9\tX\t0\n", NATIVE + "II\t1\t10\tX\t0\n")) {
            Files.writeString(files.get(7), value);
            invalid(files);
        }
    }

    @Test void rejectsBadCountsAndBodiesBeforeOutput() throws IOException {
        for (String row : List.of("", "I\t0\t1\tX\t-1\n", "I\t0\t1\tX\t1.2\n",
                "I\t0\t1\tX\t2147483646\nI\t1\t2\tX\t1\n", "I\t0\t1\tX\t2147483648\n",
                "I\t0\t1\tX\t\n", "I\t0\t1\t\t0\n", "I\t0\t0\tX\t0\n", "I\t0\t101\tX\t1\n",
                "I\t0\t1\tX\t1\nI\t0\t1\tX\t1\n", "I\t0\t1\tX\t1\nII\t1\t2\tX\t1\n"))
            invalid(samples(NATIVE, row));
    }

    @Test void rejectsInvalidGeoLabelsAndCoverage() throws IOException {
        String row = "I\t0\t10\tgene_win1\t0\t+\t1\t9\t10\t0.9\n";
        for (String value : List.of(row.replace("_win1", ""), row.replace("_win1", "_win0"),
                row.replace("0.9", "NaN"), row.replace("0.9", "0.8"), row.replace("\t9\t10", "\t9\t11"),
                row + "I\t10\t20\tgene_win1\t0\t+\t1\t9\t10\t0.9\n"))
            invalid(samples(GEO, value));
        var files = samples(GEO, row);
        Files.writeString(files.get(3), GEO + row.replace('+', '-'));
        invalid(files);
    }
}
