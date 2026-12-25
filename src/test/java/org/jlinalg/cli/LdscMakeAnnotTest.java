/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.Locale;
import java.util.zip.GZIPInputStream;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import static java.nio.charset.StandardCharsets.UTF_8;
import static org.junit.jupiter.api.Assertions.*;

class LdscMakeAnnotTest {
    @TempDir Path dir;
    private int sequence;
    private static final String MANIFEST = "annotation\tbed\tgene_set\twindow\n";
    private static final String COORDS = "GENE CHR START END\n";

    private Path file(String name, String content) throws IOException {
        Path file = dir.resolve(name);
        Files.createDirectories(file.getParent());
        if (name.endsWith(".gz")) {
            try (var out = new GZIPOutputStream(Files.newOutputStream(file))) {
                out.write(content.getBytes(UTF_8));
            }
        } else Files.writeString(file, content);
        return file;
    }

    private Path panel() throws IOException {
        var text = new StringBuilder();
        for (int i = 0; i < 8; i++)
            text.append("1 rs").append(i+1).append(' ').append(i/8.0).append(' ').append(i+1).append(" A G\n");
        return file("reference panel.bim", text.toString());
    }

    private Path run(int expected, Path bim, String build, String... extra) throws IOException {
        Path out = dir.resolve("analysis " + (++sequence));
        var args = new ArrayList<>(List.of("make-annot", "--bimfile", bim.toString(),
                "--genome-build", build, "--out", out.toString()));
        args.addAll(List.of(extra));
        var bytes = new ByteArrayOutputStream();
        try (var stream = new PrintStream(bytes, true, UTF_8)) {
            int code = LdscToolsCli.run(args.toArray(String[]::new), stream, stream);
            assertEquals(expected, code, bytes.toString(UTF_8));
        }
        for (String table : List.of("thin.annot.gz", "reference.annot.gz", "reference.tsv"))
            assertEquals(expected == 0, Files.isRegularFile(out.resolve(table)), table);
        if (expected != 0) {
            String label = expected == 3 ? "SKIP3" : "FAIL2";
            assertTrue(bytes.toString(UTF_8).contains(label), bytes.toString(UTF_8));
            assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(label));
        }
        return out;
    }

    private static List<String> gzip(Path file) throws IOException {
        try (var in = new GZIPInputStream(Files.newInputStream(file))) {
            return new String(in.readAllBytes(), UTF_8).lines().toList();
        }
    }

    /** Inspect the same eight variants in all three representations, including row order. */
    private static void check(Path out, String coordinate, String labels, String... rows) throws IOException {
        var thin = gzip(out.resolve("thin.annot.gz"));
        var full = gzip(out.resolve("reference.annot.gz"));
        var reference = Files.readAllLines(out.resolve("reference.tsv"));
        assertEquals(8, rows.length);
        assertEquals(9, thin.size());
        assertEquals(9, full.size());
        assertEquals(9, reference.size());
        assertEquals(labels, thin.get(0));
        assertEquals("CHR\tBP\tSNP\tCM\t" + labels, full.get(0));
        assertEquals("variant\tcoordinate\t" + labels, reference.get(0));
        for (int i = 0; i < rows.length; i++) {
            int bp = i+1;
            String id = "rs" + bp;
            assertEquals(rows[i], thin.get(bp), id);
            String[] marker = full.get(bp).split("\t", 5);
            assertEquals("1", marker[0]);
            assertEquals(bp, Integer.parseInt(marker[1]));
            assertEquals(id, marker[2]);
            assertEquals(i/8.0, Double.parseDouble(marker[3]));
            assertEquals(rows[i], marker[4], id);
            String[] row = reference.get(bp).split("\t", 3);
            assertEquals(id, row[0]);
            if (coordinate.equals("retained-index")) assertEquals(coordinate, row[1]);
            else assertEquals(coordinate.equals("cm") ? i/8.0 : bp, Double.parseDouble(row[1]));
            assertEquals(rows[i], row[2], id);
        }
    }

    @Test void unsortedCompressedBedMergesOverlapsAndConvertsZeroBasedHalfOpenIntervals() throws IOException {
        Path bed = file("peaks.bed.gz", "chr1\t6\t7\nchr2\t0\t8\n1\t1\t3\n1\t2\t4\n");
        Path out = run(0, panel(), "GRCh37", "--bed-file", bed.toString());
        // [1,3) and [2,4) jointly cover BIM positions 2, 3 and 4. [6,7) covers position 7.
        check(out, "bp", "ANNOT", "0","1","1","1","0","0","1","0");
    }

    @Test void usesInclusiveGeneBoundsAndClipsExpandedWindowsAtTheFirstBase() throws IOException {
        Path genes = file("genes.txt", "A\nB\nC\n");
        Path coords = file("mapping.txt", COORDS + "B 1 5 6\nA 1 1 1\nC 2 1 8\nother 1 1 8\n");
        Path out = run(0, panel(), "GRCh38", "--gene-set-file", genes.toString(),
                "--gene-coord-file", coords.toString(), "--windowsize", "1",
                "--name", "Targets", "--include-base", "true", "--coordinate", "cm");
        check(out, "cm", "base\tTargets", "1\t1","1\t1","1\t0","1\t1","1\t1","1\t1","1\t1","1\t0");
    }

    @Test void manifestResolvesRelativePathsAndPreservesColumnOrderIncludingZeroWindow() throws IOException {
        file("nested/inputs/selected.txt", "Z\nY\n");
        file("nested/inputs/regions.bed", "1\t0\t1\n1\t4\t6\n");
        Path genes = file("coords.tsv", "GENE\tCHR\tSTART\tEND\nY\t1\t3\t5\nZ\t1\t5\t7\n");
        Path manifest = file("nested/list.tsv", MANIFEST
                + "Zgenes\t.\tinputs/selected.txt\t0\nApeaks\tinputs/regions.bed\t.\t.\n");
        Path out = run(0, panel(), "GRCh38", "--annotations", manifest.toString(),
                "--gene-coord-file", genes.toString(), "--coordinate", "retained-index");
        check(out, "retained-index", "Zgenes\tApeaks", "0\t1","0\t0","1\t0","1\t0","1\t1","1\t1","1\t0","0\t0");
    }

    @Test void keepsDistinctNamesAtRepeatedPositionsAndWarns() throws IOException {
        Path bim = file("repeat.bim", "1 a 0 1 A C\n1 b 0.1 2 A G\n1 c 0.1 2 T C\n1 d 0.2 3 C G\n");
        Path bed = file("repeat.bed", "1\t1\t2\n");
        Path out = run(0, bim, "GRCh38", "--bed-file", bed.toString());
        assertEquals(List.of("ANNOT","0","1","1","0"), gzip(out.resolve("thin.annot.gz")));
        var reference = Files.readAllLines(out.resolve("reference.tsv"));
        assertEquals(List.of("a","b","c","d"), reference.stream().skip(1).map(s -> s.split("\t")[0]).toList());
        String warning = Files.readString(out.resolve("WARNINGS.md")).toLowerCase(Locale.ROOT);
        assertTrue(warning.matches("(?s).*(repea|duplicat|same|shar|multiple|distinct|tied).*"), warning);
    }

    @Test void retainsAllVariantsForAZeroHitAnnotationAndWarns() throws IOException {
        Path bed = file("outside.bed", "chr1\t8\t10\n");
        Path out = run(0, panel(), "GRCh37", "--bed-file", bed.toString(), "--name", "Outside");
        check(out, "bp", "Outside", "0","0","0","0","0","0","0","0");
        String warning = Files.readString(out.resolve("WARNINGS.md")).toLowerCase(Locale.ROOT);
        assertTrue(warning.matches("(?s).*(zero|no |none|empty|0 (hit|variant|snp|overlap)).*"), warning);
    }

    @Test void rejectsMixedUnsortedDuplicateAndInvalidBimRows() throws IOException {
        Path bed = file("ok.bed", "1\t0\t10\n");
        for (String second : List.of("2 b 0.1 4 A T", "1 b 0.1 2 A T", "1 a 0.1 4 A T",
                "1 b 0.1 0 A T", "1 b 0.1 4 A", "1 b NaN 4 A T")) {
            Path bim = file("invalid.bim", "1 a 0 3 A C\n" + second + "\n");
            run(2, bim, "GRCh37", "--bed-file", bed.toString());
        }
    }

    @Test void rejectsBadIntervalsAndIncompleteGeneDataWithoutPartialTables() throws IOException {
        Path bim = panel();
        for (String interval : List.of("1\t-1\t2", "1\t5\t3", "1\tone\t2", "1\t4")) {
            Path bed = file("invalid.bed", "1\t0\t2\n" + interval + "\n");
            run(2, bim, "GRCh38", "--bed-file", bed.toString());
        }
        Path selected = file("genes", "A\n");
        for (String coord : List.of("A 1 0 3", "A 1 4 2", "A 1 5", "A 1 1 inf")) {
            Path coords = file("invalid.txt", COORDS + coord + "\n");
            run(2, bim, "GRCh38", "--gene-set-file", selected.toString(),
                    "--gene-coord-file", coords.toString(), "--windowsize", "0");
        }
    }

    @Test void rejectsDuplicateManifestNamesAndAmbiguousSources() throws IOException {
        file("ok.bed", "1\t0\t2\n");
        file("genes", "A\n");
        Path mapping = file("mapping", COORDS + "A 1 2 3\n");
        for (String second : List.of("Same\tok.bed\t.\t.", "Other\tok.bed\tgenes\t1",
                "Other\t.\t.\t.", "Other\t.\tgenes\t-1")) {
            Path manifest = file("invalid.tsv", MANIFEST + "Same\tok.bed\t.\t.\n" + second + "\n");
            run(2, panel(), "GRCh37", "--annotations", manifest.toString(), "--gene-coord-file", mapping.toString());
        }
    }

    @Test void missingFilesSkipTheEntireAnalysisIncludingAnEarlierValidManifestColumn() throws IOException {
        Path bim = panel();
        Path bed = file("first.bed", "1\t0\t3\n");
        Path manifest = file("missing.tsv", MANIFEST + "First\tfirst.bed\t.\t.\nSecond\tabsent.bed\t.\t.\n");
        run(3, bim, "GRCh37", "--annotations", manifest.toString());
        run(3, bim, "GRCh38", "--bed-file", dir.resolve("absent.bed").toString());
        run(3, dir.resolve("absent.bim"), "GRCh37", "--bed-file", bed.toString());
        run(3, bim, "GRCh38", "--gene-set-file", file("set.txt", "A\n").toString(),
                "--gene-coord-file", dir.resolve("absent.tsv").toString(), "--windowsize", "5");
    }
    @Test void studyPointIncludesBedStartOnlyWhenRequested() throws IOException {
        var bed = file("points.bed", "chr1\t2\t4\n");
        var out = run(0, panel(), "GRCh37", "--bed-file", bed.toString(), "--snp-convention", "p023-point");
        check(out, "bp", "ANNOT", "0","1","1","1","0","0","0","0");
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("P023"));
        run(2, panel(), "GRCh37", "--gene-set-file", file("ids", "A\n").toString(),
                "--gene-coord-file", file("coords", COORDS + "A 1 2 4\n").toString(),
                "--windowsize", "0", "--snp-convention", "p023-point");
    }

    @Test void retainsSignedGeneticMapOrigins() throws IOException {
        var bim = file("signed.bim", "2 a -0.0014153337 10 G C\n2 b -1e-4 11 T G\n2 c 0 12 A G\n");
        var bed = file("signed.bed", "chr2\t9\t10\n");
        var out = run(0, bim, "GRCh37", "--bed-file", bed.toString(), "--coordinate", "cm");
        assertEquals(List.of("variant\tcoordinate\tANNOT","a\t-0.0014153337\t1","b\t-1e-4\t0","c\t0\t0"),
                Files.readAllLines(out.resolve("reference.tsv")));
        assertEquals("2\t10\ta\t-0.0014153337\t1", gzip(out.resolve("reference.annot.gz")).get(1));
    }

    @Test void checksBuildMapAndSourceConflicts() throws IOException {
        var bed = file("input.bed", "1\t0\t8\n").toString();
        run(2, panel(), "unknown", "--bed-file", bed);
        run(2, panel(), "GRCh37", "--bed-file", bed, "--name", "SNP");
        run(2, panel(), "GRCh37", "--bed-file", bed, "--include-base", "true", "--name", "BASE");
        run(2, panel(), "GRCh37", "--bed-file", bed, "--windowsize", "1");
        run(2, panel(), "GRCh37", "--bed-file", bed, "--gene-set-file", bed);
        run(2, file("reverse.bim","1 a 1 1 C G\n1 b 0 2 G T\n"), "GRCh37",
                "--bed-file", bed, "--coordinate", "cm");
    }

    @Test void auditsUnavailableGeneCoordinatesSeparatelyFromOtherChromosomes() throws IOException {
        var out = run(0, panel(), "GRCh37", "--gene-set-file", file("genes","A\nB\nC\n").toString(),
                "--gene-coord-file", file("genes.gz", "CHR END GENE START\n1 2 A 1\n1 3 A 2\n2 1 B 1\n").toString(),
                "--windowsize", "0");
        assertEquals(List.of("annotation\tgene\tloci\ton_chromosome\tstatus", "ANNOT\tA\t2\t2\tincluded",
                "ANNOT\tB\t1\t0\tother_chromosome", "ANNOT\tC\t0\t0\tunmapped"),
                Files.readAllLines(out.resolve("gene-audit.tsv")));
        assertEquals("chr1\t0\t3\tANNOT\n", Files.readString(out.resolve("intervals.bed")));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("1 of 3"));
    }
}
