/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.Locale;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

/** Exercise plotting from synthetic model exports without an external GATK installation. */
class GatkSegmentPlotTest {
    @TempDir Path dir;
    private int next;

    private static final String HD = "@HD\tVN:1.6\tSO:coordinate\n";
    private static final String ONE = "@SQ\tSN:chr1\tLN:5000\n";
    private static final String TWO = "@SQ\tSN:chr2\tLN:4000\n";
    private static final String SAMPLE = HD + ONE + TWO + "@RG\tID:GATKCopyNumber\tSM:T\n";
    private static final String MODEL = SAMPLE + GatkCopyTable.MODEL + "\n"
            + "chr1\t1\t200\t2\t2\t-1.2\t-1\t-0.8\t0.1\t0.2\t0.3\n"
            + "chr2\t1\t100\t1\t1\t-0.2\t0\t0.1\t0.35\t0.4\t0.45\n";
    private static final String RATIOS = SAMPLE + GatkCopyTable.RATIOS + "\n"
            + "chr1\t1\t100\t-1\nchr1\t101\t200\t0\nchr2\t1\t100\t1\n";
    private static final String HETS = SAMPLE + GatkCopyTable.COUNTS + "\n"
            + "chr1\t1\t12\t4\tA\tC\nchr1\t200\t3\t9\tG\tA\nchr2\t50\t8\t8\tT\tC\n";

    private String file(String name, String contents) throws Exception {
        return Files.writeString(dir.resolve(name), contents).toString();
    }

    private Path plot(int expected, String model, String ratios, String hets, String... extra) throws Exception {
        Path out = dir.resolve("result" + next++);
        var args = new ArrayList<>(List.of("--method", "plot-modeled-segments",
                "--segments", file("model.seg", model), "--out", out.toString(),
                "--minimum-contig-length", "1"));
        if (ratios != null) args.addAll(List.of("--ratios", file("ratios.tsv", ratios)));
        if (hets != null) args.addAll(List.of("--hets", file("hets.tsv", hets)));
        args.addAll(List.of(extra));
        var bytes = new ByteArrayOutputStream();
        try (var log = new PrintStream(bytes, true, StandardCharsets.UTF_8)) {
            assertEquals(expected, GatkToolsCli.run(args.toArray(String[]::new), log, log),
                    () -> bytes.toString(StandardCharsets.UTF_8));
        }
        String status = Files.readString(out.resolve("analysis-status.json")).replaceAll("\\s", "");
        assertTrue(status.contains("\"exit_code\":" + expected), status);
        assertFalse(Files.exists(out.resolve("work")));
        if (expected != 0) {
            String warning = Files.readString(out.resolve("WARNINGS.md"));
            assertTrue(warning.contains(expected == 2 ? "FAIL2" : "SKIP3"), warning);
            try (var files = Files.list(out)) {
                var partial = files.filter(p -> p.getFileName().toString().matches(".*\\.(tsv|svg|png|html)")).toList();
                assertTrue(partial.isEmpty(), partial.toString());
            }
        } else {
            for (String name : List.of("segments.html", "segments.svg", "points.tsv", "posteriors.tsv"))
                assertTrue(Files.size(out.resolve(name)) > 0, name);
        }
        return out;
    }

    private static List<String[]> points(Path out) throws Exception {
        List<String> lines = Files.readAllLines(out.resolve("points.tsv"));
        assertEquals("track\tsegment\tcontig\tstart\tend\tposition\tgenome_position\tvalue\tstatus", lines.get(0));
        return lines.stream().skip(1).map(line -> line.split("\t", -1)).toList();
    }

    private static List<Double> values(Path out, String track) throws Exception {
        return points(out).stream().filter(r -> r[0].equals(track))
                .map(r -> Double.valueOf(r[7])).sorted().toList();
    }

    @Test void plotsLinearCopyRatiosAndUnfoldedAlternateFractions() throws Exception {
        Path out = plot(0, MODEL, RATIOS, HETS, "--maximum-copy-ratio", "4");
        assertEquals(List.of(0.5, 1.0, 2.0), values(out, "COPY_RATIO"));
        // A 9/12 alternate fraction stays 0.75 even though the model describes the minor fraction.
        assertEquals(List.of(0.25, 0.5, 0.75), values(out, "ALT_FRACTION"));
        String svg = Files.readString(out.resolve("segments.svg"));
        assertTrue(svg.contains("<svg") && svg.contains("</svg>"));
        assertTrue(svg.indexOf("chr1") >= 0 && svg.indexOf("chr1") < svg.indexOf("chr2"));
    }

    @Test void eitherSignalCanBeDisplayedAlone() throws Exception {
        Path cr = plot(0, MODEL, RATIOS, null);
        assertEquals(3, points(cr).size());
        assertEquals(List.of(0.5, 1.0, 2.0), values(cr, "COPY_RATIO"));
        Path af = plot(0, MODEL, null, HETS);
        assertEquals(3, points(af).size());
        assertEquals(List.of(0.25, 0.5, 0.75), values(af, "ALT_FRACTION"));
    }

    @Test void zeroDepthIsReportedAsMissing() throws Exception {
        Path out = plot(0, MODEL, RATIOS, HETS.replace("\t12\t4\t", "\t0\t0\t"));
        var missing = points(out).stream().filter(p -> p[8].equals("ZERO_DEPTH")).toList();
        assertEquals(1, missing.size());
        assertEquals("ALT_FRACTION", missing.get(0)[0]);
        assertEquals("NA", missing.get(0)[7]);
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).toLowerCase(Locale.ROOT).contains("zero depth"));
    }

    @Test void displayDictionaryCanReorderAndSubsetTheModel() throws Exception {
        Path reverse = plot(0, MODEL, RATIOS, HETS, "--sequence-dictionary", file("reverse.dict", HD + TWO + ONE));
        String svg = Files.readString(reverse.resolve("segments.svg"));
        assertTrue(svg.indexOf("chr2") >= 0 && svg.indexOf("chr2") < svg.indexOf("chr1"));
        Path subset = plot(0, MODEL, RATIOS, HETS, "--sequence-dictionary", file("subset.dict", HD + TWO));
        String selected = Files.readString(subset.resolve("segments.svg"));
        assertTrue(selected.contains("chr2"));
        assertFalse(selected.contains("chr1"));
    }

    @Test void rejectsWrongSamplesOnEitherAxis() throws Exception {
        plot(2, MODEL, RATIOS.replace("SM:T", "SM:X"), HETS);
        plot(2, MODEL, RATIOS, HETS.replace("SM:T", "SM:X"));
    }

    @Test void rejectsWrongNumbersOfPointsForEitherTrack() throws Exception {
        plot(2, MODEL.replace("\t200\t2\t2\t", "\t200\t1\t2\t"), RATIOS, HETS);
        plot(2, MODEL.replace("\t200\t2\t2\t", "\t200\t2\t3\t"), RATIOS, HETS);
    }

    @Test void rejectsInvalidQuantilesWithoutPublishingPlots() throws Exception {
        plot(2, MODEL.replace("-1.2\t-1\t-0.8", "-1.2\t-0.7\t-0.8"), RATIOS, HETS);
        plot(2, MODEL.replace("0.35\t0.4\t0.45", "0.35\t0.4\t0.51"), RATIOS, HETS);
        plot(2, MODEL.replace("-1.2\t-1\t-0.8", "-1.2\tNaN\t-0.8"), RATIOS, HETS);
    }

    @Test void rejectsCoordinatesOutsideTheSequence() throws Exception {
        plot(2, MODEL, RATIOS.replace("chr2\t1\t100", "chr2\t1\t4001"), HETS);
        plot(2, MODEL, RATIOS, HETS.replace("chr2\t50\t", "chr2\t4001\t"));
        plot(2, MODEL.replace("chr1\t1\t200", "chr1\t0\t200"), RATIOS, HETS);
    }

    @Test void rejectsMissingSignalsOrInvalidScale() throws Exception {
        plot(2, MODEL, null, null);
        plot(2, MODEL, RATIOS, HETS, "--maximum-copy-ratio", "0");
        plot(2, MODEL, RATIOS, HETS, "--maximum-copy-ratio", "NaN");
    }

    @Test void missingFileSkipsWithNoPartialPlot() throws Exception {
        plot(3, MODEL, RATIOS, null, "--hets", dir.resolve("missing.tsv").toString());
        plot(3, MODEL, null, HETS, "--ratios", dir.resolve("absent.tsv").toString());
    }
}
