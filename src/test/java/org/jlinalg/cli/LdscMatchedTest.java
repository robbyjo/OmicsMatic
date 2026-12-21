/* Copyright (C) 2026 JLinAlg contributors
 * SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Collections;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.function.Consumer;
import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import static java.nio.charset.StandardCharsets.UTF_8;
import static org.junit.jupiter.api.Assertions.*;

class LdscMatchedTest {
    @TempDir Path dir;
    private Path reference, statistics, ld;
    private static final List<String> OUTPUTS = List.of("results.tsv", "matches.tsv", "fits.tsv", "deletes.tsv");

    @BeforeEach void prepare() throws IOException {
        reference = dir.resolve("reference.tsv");
        statistics = dir.resolve("association statistics.tsv");
        ld = dir.resolve("ld.tsv");
        panel(false);
    }

    private static boolean inA(int i) { return i % 10 == 0; }

    private static boolean inB(int i, boolean overlapping) {
        return overlapping ? i % 20 == 0 || i % 20 == 1 : i % 10 == 1;
    }

    private static double perSnp(int i, boolean overlapping) {
        return .00025 + (inA(i) ? .000035 : 0) + (inB(i, overlapping) ? .000085 : 0);
    }

    /** Known joint model. The second panel uses signed LD, overlapping annotations and
     * a strict subset of regression rows. LD partners still come from the full panel. */
    private void panel(boolean overlapping) throws IOException {
        var ref = new StringBuilder("SNP\tCHR\tBP\tMAF\tTSS_DISTANCE\tCOUNTED\tPOOL\tbase\tA\tB\n");
        var stats = new StringBuilder("SNP\tN\tCHISQ\tWEIGHT_LD\n");
        var pairs = new StringBuilder("SNP\tPARTNER\tR2_ADJ\n");
        for (int i = 1; i <= 400; i++) {
            String snp = "rs" + i;
            boolean a = inA(i), b = inB(i, overlapping);
            ref.append(snp).append("\t1\t").append(10 * i).append("\t0.25\t250\t1\t")
                    .append(a || b ? 0 : 1).append("\t1\t").append(a ? 1 : 0).append('\t')
                    .append(b ? 1 : 0).append('\n');
            if (overlapping && i % 13 == 0) continue;
            int partner = i % 2 == 1 ? i + 1 : i - 1;
            double r2 = ((i - 1) / 2) % 2 == 0 ? -.002 : .3;
            if (overlapping && partner < i)
                pairs.append(snp).append("\trs").append(partner).append('\t').append(r2).append('\n');
            pairs.append(snp).append('\t').append(snp).append("\t1\n");
            if (overlapping && partner > i)
                pairs.append(snp).append("\trs").append(partner).append('\t').append(r2).append('\n');
            // Vary N so that the all-SNP annotation and a free intercept are independent.
            int n = 5000 + (i % 17) * 200;
            double signal = perSnp(i, overlapping) + (overlapping ? r2 * perSnp(partner, true) : 0);
            double chi = 1.02 + n * signal + 1e-8 * (i % 7 - 3);
            stats.append(snp).append('\t').append(n).append('\t').append(chi)
                    .append('\t').append(1 + .15 * (i % 11)).append('\n');
        }
        Files.writeString(reference, ref);
        Files.writeString(statistics, stats);
        Files.writeString(ld, pairs);
    }

    private Path run(String name, int expected, String controlMode, String... extra) throws IOException {
        Path out = dir.resolve(name);
        var args = new ArrayList<>(List.of("matched", "--reference", reference.toString(),
                "--statistics", statistics.toString(), "--ld", ld.toString(), "--targets", "A,B",
                "--maf-cuts", "0.2", "--distance-cuts", "1000", "--seed", "17", "--blocks", "4",
                "--repeats", "5", "--intercept", "free", "--controls", controlMode, "--out", out.toString()));
        args.addAll(List.of(extra));
        var messages = new ByteArrayOutputStream();
        try (var stream = new PrintStream(messages, true, UTF_8)) {
            int code = LdscToolsCli.run(args.toArray(String[]::new), stream, stream);
            assertEquals(expected, code, messages.toString(UTF_8));
        }
        for (String file : OUTPUTS)
            assertEquals(expected == 0, Files.isRegularFile(out.resolve(file)), name + " " + file);
        if (expected == 3) assertTrue(messages.toString(UTF_8).contains("SKIP3"), messages.toString(UTF_8));
        return out;
    }

    private static Map<String,Double> estimates(Path out) throws IOException {
        // Two annotations, five matched repeats plus the observed fit, four paired delete blocks.
        assertEquals(1 + 2 * 40 * 5, Files.readAllLines(out.resolve("matches.tsv")).size());
        assertEquals(1 + 2 * 6, Files.readAllLines(out.resolve("fits.tsv")).size());
        assertEquals(1 + 2 * 6 * 4, Files.readAllLines(out.resolve("deletes.tsv")).size());
        var values = new HashMap<String,Double>();
        try (var table = AnalysisFileSupport.open(out.resolve("results.tsv"), "annotation",
                "observed_per_snp", "control_mean", "fold", "delta_se")) {
            for (var row : table) {
                assertTrue(row.isConsistent());
                double estimate = Double.parseDouble(row.get("observed_per_snp"));
                double control = Double.parseDouble(row.get("control_mean"));
                double se = Double.parseDouble(row.get("delta_se"));
                assertTrue(Double.isFinite(control) && control != 0);
                assertTrue(Double.isFinite(se) && se >= 0);
                assertEquals(estimate / control, Double.parseDouble(row.get("fold")), 1e-11);
                assertNull(values.put(row.get("annotation"), estimate));
            }
        }
        assertEquals(Set.of("A", "B"), values.keySet());
        return values;
    }

    @Test void seededSimultaneousDrawsAndAllFitOutputsAreReproducible() throws IOException {
        Path first = run("first", 0, "simultaneous");
        Path again = run("repeat", 0, "simultaneous");
        for (String file : OUTPUTS)
            assertArrayEquals(Files.readAllBytes(first.resolve(file)), Files.readAllBytes(again.resolve(file)), file);
        var estimates = estimates(first);
        assertEquals(.000285, estimates.get("A"), 1e-10);
        assertEquals(.000335, estimates.get("B"), 1e-10);
    }

    @Test void oneAtATimeKeepsTheJointObservedFitButChangesTheControlFits() throws IOException {
        var joint = run("joint", 0, "simultaneous");
        var individual = run("one", 0, "one-at-time");
        assertEquals(estimates(joint), estimates(individual));
        assertNotEquals(Files.readString(joint.resolve("results.tsv")),
                Files.readString(individual.resolve("results.tsv")));
    }

    @Test void signedEdgesAndReferenceOverlapUseTheFullCountedUniverse() throws IOException {
        panel(true);
        var estimates = estimates(run("overlap", 0, "simultaneous"));
        // In each target 20 of the 40 counted SNPs also carry the other annotation.
        assertEquals(.000285 + .5 * .000085, estimates.get("A"), 1e-10);
        assertEquals(.000335 + .5 * .000035, estimates.get("B"), 1e-10);
    }

    private static void change(Path path, Consumer<List<String>> edit) throws IOException {
        var lines = Files.readAllLines(path);
        edit.accept(lines);
        Files.write(path, lines);
    }

    @Test void rejectsDuplicateReferenceAndOverlappingControlPool() throws IOException {
        change(reference, lines -> lines.set(2, lines.get(2).replace("rs2\t", "rs1\t")));
        run("duplicate", 2, "simultaneous");
        panel(false);
        change(reference, lines -> lines.set(1, "rs1\t1\t10\t0.25\t250\t1\t1\t1\t0\t1"));
        run("overlappingPool", 2, "simultaneous");
    }

    @Test void rejectsMissingOrReorderedOrDuplicateStatisticsKeys() throws IOException {
        change(statistics, lines -> Collections.swap(lines, 1, 2));
        run("swapped", 2, "simultaneous");
        panel(false);
        change(statistics, lines -> lines.set(2, lines.get(1)));
        run("repeated", 2, "simultaneous");
        panel(false);
        change(statistics, lines -> lines.set(3, lines.get(3).replace("rs3\t", "absent\t")));
        run("absent", 2, "simultaneous");
    }

    @Test void incompleteDiagonalAndRepeatedOrOutOfOrderEdgesCannotPublishTables() throws IOException {
        change(ld, lines -> lines.remove(400));
        run("short", 2, "one-at-time");
        panel(false);
        change(ld, lines -> lines.add(1, lines.get(1)));
        run("duplicateEdge", 2, "simultaneous");
        panel(true);
        change(ld, lines -> Collections.swap(lines, 1, 2));
        run("edgeOrder", 2, "simultaneous");
    }

    @Test void rejectsNonfiniteOrUnknownPartners() throws IOException {
        panel(true);
        change(ld, lines -> lines.set(2, "rs1\trs2\tNaN"));
        run("nan", 2, "one-at-time");
        change(ld, lines -> lines.set(2, "rs1\trs401\t0.3"));
        run("unknown", 2, "one-at-time");
    }

    @Test void rankDeficientDeleteFitCannotLeavePartialResults() throws IOException {
        // All A members now occur in the first delete block. The full design still has rank.
        change(reference, lines -> {
            for (int i = 1; i <= 400; i++) {
                String[] fields = lines.get(i).split("\t");
                fields[8] = i <= 40 ? "1" : "0";
                fields[6] = i <= 40 || inB(i, false) ? "0" : "1";
                lines.set(i, String.join("\t", fields));
            }
        });
        run("singular", 2, "simultaneous");
    }

    @Test void unsupportedModeAndUnknownArgumentFailClosed() throws IOException {
        run("unsupported", 2, "random");
        run("ignored", 2, "simultaneous", "--unknown", "yes");
    }

    @Test void absentLdFileSkipsWithNoPublishedTables() throws IOException {
        ld = dir.resolve("absent.tsv");
        run("skip", 3, "one-at-time");
    }
}
