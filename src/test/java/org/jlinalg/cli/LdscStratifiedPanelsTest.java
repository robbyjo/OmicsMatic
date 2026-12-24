/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import com.google.gson.JsonParser;
import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.function.IntPredicate;
import java.util.stream.IntStream;
import java.util.zip.GZIPOutputStream;
import org.jlinalg.xwas.StratifiedLdsc;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;

/** Original-prefix panel assembly, trait-specific SNP joins and partitioned model admission. */
class LdscStratifiedPanelsTest {
    private static final int ROWS = 220;
    private static final int BLOCKS = 10;
    private static final String SINGLE = "trait\tfile\nheight\theight.tsv\n";
    @TempDir Path dir;

    private static int chromosome(int i) { return i / 10 + 1; }
    private static int bp(int i) { return 1000 + i; }
    private static String id(int i) { return "rs" + (i + 1); }
    private static double maf(int i) {
        return switch (i % 10) {
            case 0 -> .02;
            case 1 -> .05;
            case 2 -> .5;
            default -> .23;
        };
    }
    private static int coding(int i) { return i % 3 == 0 ? 1 : 0; }
    private static int peak(int i) { return i % 4 < 2 ? 1 : 0; }
    private static int n(int i) { return 90_000 + i; }
    private static double weight(int i) { return 1.5 + (i % 11) * .19; }
    private static double[] scores(int i) {
        return new double[]{5.0 + i * .02, .1 + (i % 17) * .13, .23 + (i % 13) * .17};
    }
    private static double z(int i) {
        if (i == 37) return 10;
        if (i == 70) return 5;
        if (i == 80) return -5;
        double[] x = scores(i);
        return (i % 2 == 0 ? 1 : -1) * Math.sqrt(1.02 + .08*x[0] + .04*x[1] + .12*x[2] + (i % 7)*.05);
    }

    private void write(String name, CharSequence text) throws IOException {
        if (name.endsWith(".gz")) {
            try (var stream = new GZIPOutputStream(Files.newOutputStream(dir.resolve(name)))) {
                stream.write(text.toString().getBytes(StandardCharsets.UTF_8));
            }
        } else Files.writeString(dir.resolve(name), text);
    }

    private void trait(String name, IntPredicate include) throws IOException {
        // Reverse the GWAS order. Neither the off-panel N nor its Z may affect the cutoff.
        var data = new StringBuilder("SNP\tN\tZ\nnotInPanel\t900000\t20\n");
        for (int i = ROWS-1; i >= 0; i--) {
            if (include.test(i)) data.append(id(i)).append('\t').append(n(i)).append('\t').append(z(i)).append('\n');
        }
        write(name, data);
    }

    private void prepare(String list) throws IOException {
        write("traits.tsv", list);
        trait("height.tsv", i -> true);
        var base = new StringBuilder("CHR\tSNP\tBP\tbaseL2\tcodingL2\n");
        var target = new StringBuilder("CHR\tSNP\tBP\tpeakL2\n");
        var wt = new StringBuilder("CHR\tSNP\tBP\tL2\n");
        var baseAnnot = new StringBuilder("CHR\tSNP\tBP\tCM\tbase\tcoding\n");
        var targetAnnot = new StringBuilder("CHR\tSNP\tBP\tCM\tpeak\n");
        var frq = new StringBuilder("CHR SNP A1 A2 MAF NCHROBS\n");
        for (int i = 0; i < ROWS; i++) {
            String locus = chromosome(i) + "\t" + id(i) + "\t" + bp(i) + "\t";
            double[] x = scores(i);
            base.append(locus).append(x[0]).append('\t').append(x[1]).append('\n');
            target.append(locus).append(x[2]).append('\n');
            wt.append(locus).append(weight(i)).append('\n');
            baseAnnot.append(locus).append("0\t1\t").append(coding(i)).append('\n');
            targetAnnot.append(locus).append("0\t").append(peak(i)).append('\n');
            frq.append(chromosome(i)).append(' ').append(id(i)).append(" A C ")
                    .append(maf(i)).append(" 1000\n");
        }
        write("base.l2.ldscore.gz", base);
        write("target.l2.ldscore", target);
        write("wt.l2.ldscore", wt);
        write("base.annot.gz", baseAnnot);
        write("target.annot.gz", targetAnnot);
        write("freq.frq", frq);
        for (boolean all : List.of(false, true)) {
            var count = counts(all);
            String suffix = all ? ".l2.M" : ".l2.M_5_50";
            write("base" + suffix, (int)count[0] + "\t" + (int)count[1] + "\n");
            write("target" + suffix, (int)count[2] + "\n");
        }
    }

    private static double[][] products(boolean all) {
        var p = new double[3][3];
        for (int i = 0; i < ROWS; i++) {
            if (!all && maf(i) <= .05) continue;
            int[] x = {1, coding(i), peak(i)};
            for (int a = 0; a < 3; a++) for (int b = 0; b < 3; b++) p[a][b] += x[a] * x[b];
        }
        return p;
    }

    private static double[] counts(boolean all) { return products(all)[0]; }
    private Path output(String name) { return dir.resolve("results").resolve(name); }

    private String run(int code, boolean all, String... extra) {
        var args = new ArrayList<>(List.of("partitioned", "--traits", dir.resolve("traits.tsv").toString(),
                "--w-ld", dir.resolve("wt").toString(), "--overlap-annot", "true",
                "--n-blocks", Integer.toString(BLOCKS), "--out", output("").toString(),
                "--no-config", "--no-log"));
        if (!List.of(extra).contains("--ref-ld-chr"))
            args.addAll(List.of("--ref-ld", dir.resolve("base") + "," + dir.resolve("target")));
        if (all) args.addAll(List.of("--not-m-5-50", "true"));
        else args.addAll(List.of("--frqfile", dir.resolve("freq").toString()));
        args.addAll(List.of(extra));
        var logs = new ByteArrayOutputStream();
        try (var stream = new PrintStream(logs, true, StandardCharsets.UTF_8)) {
            int exit = LdscToolsCli.run(args.toArray(String[]::new), stream, stream);
            assertEquals(code, exit, logs.toString(StandardCharsets.UTF_8));
        }
        return logs.toString(StandardCharsets.UTF_8);
    }

    private List<Map<String,String>> rows(String name) throws IOException {
        List<String> lines = Files.readAllLines(output(name));
        var header = lines.get(0).split("\t", -1);
        var results = new ArrayList<Map<String,String>>();
        for (int i = 1; i < lines.size(); i++) {
            var fields = lines.get(i).split("\t", -1);
            assertEquals(header.length, fields.length, name + " row " + i);
            var row = new HashMap<String,String>();
            for (int j = 0; j < header.length; j++) assertNull(row.put(header[j], fields[j]), header[j]);
            results.add(row);
        }
        return results;
    }

    private static void checkNumber(Map<String,String> row, String field, double expected) {
        assertTrue(row.containsKey(field), field);
        assertEquals(expected, Double.parseDouble(row.get(field)), 1e-10 * Math.max(1, Math.abs(expected)), field);
    }

    private void checkFit(int ordinal, String trait, boolean all, Double fixed, IntPredicate kept) throws IOException {
        int[] indices = IntStream.range(0, ROWS).filter(kept).toArray();
        var fit = StratifiedLdsc.fit(IntStream.of(indices).mapToDouble(i -> z(i) * z(i)).toArray(),
                IntStream.of(indices).mapToObj(LdscStratifiedPanelsTest::scores).toArray(double[][]::new),
                IntStream.of(indices).mapToDouble(LdscStratifiedPanelsTest::weight).toArray(),
                IntStream.of(indices).mapToDouble(LdscStratifiedPanelsTest::n).toArray(), counts(all), BLOCKS, fixed);
        var overlap = StratifiedLdsc.overlap(fit, products(all), counts(all)[0]);
        var selected = rows("estimates.tsv").stream().filter(r -> trait.equals(r.get("trait"))).toList();
        assertEquals(1, selected.size());
        var estimate = selected.get(0);
        checkNumber(estimate, "retained", indices.length);
        checkNumber(estimate, "h2", fit.totalH2());
        checkNumber(estimate, "se", fit.totalStandardError());
        checkNumber(estimate, "mean_chisq", fit.meanChiSquare());
        checkNumber(estimate, "lambda_gc", fit.lambdaGc());
        checkNumber(estimate, "intercept", fit.estimates()[3]);
        if (fixed == null) checkNumber(estimate, "intercept_se", fit.interceptStandardError());
        else assertEquals("NA", estimate.get("intercept_se"));

        String prefix = "trait-" + ordinal + "/";
        var table = rows(prefix + "overlap.tsv");
        assertEquals(3, table.size());
        assertEquals(List.of("baseL2_0", "codingL2_0", "peakL2_1"),
                table.stream().map(r -> r.get("annotation")).toList());
        for (int j = 0; j < 3; j++) {
            var category = table.get(j);
            checkNumber(category, "coefficient", overlap.coefficients()[j]);
            checkNumber(category, "coefficient_se", overlap.coefficientStandardErrors()[j]);
            checkNumber(category, "proportion_snps", overlap.snpProportions()[j]);
            checkNumber(category, "proportion_h2", overlap.h2Proportions()[j]);
            checkNumber(category, "enrichment", overlap.enrichments()[j]);
            if (j == 0) assertEquals("NA", category.get("enrichment_p"));
            else checkNumber(category, "enrichment_p", overlap.enrichmentPValues()[j]);
        }
        assertFalse(rows(prefix + "deletes.tsv").isEmpty());
        var effects = rows(prefix + "tau-star.tsv");
        assertEquals(3, effects.size());
        assertEquals("CONSTANT",effects.get(0).get("status"));
        assertEquals("NA",effects.get(0).get("tau_star"));
        for (int j = 1; j <= 2; j++) {
            var r = effects.get(j);
            double m = counts(all)[0], freq = counts(all)[j]/m;
            double sd = Math.sqrt(freq * (1 - freq));
            assertEquals(fit.totalH2() > 0 ? "OK" : "NONPOSITIVE_H2",r.get("status"));
            assertEquals(trait,r.get("trait"));
            assertEquals(all ? "all" : "common",r.get("frequency"));
            checkNumber(r,"sd",sd);
            checkNumber(r,"rows",ROWS);
            checkNumber(r,"universe",m);
            if (fit.totalH2() <= 0) {
                for (String name : List.of("tau_star","se_fixed","se_ratio")) assertEquals("NA",r.get(name));
                continue;
            }
            checkNumber(r,"tau_star",fit.estimates()[j]*sd*m/fit.totalH2());
            checkNumber(r,"se_fixed",Math.sqrt(fit.covariance()[j][j])*sd*m/fit.totalH2());
            boolean supported = true;
            for (double[] d : fit.deleteValues()) {
                double total = d[0]*m+d[1]*counts(all)[1]+d[2]*counts(all)[2];
                supported &= total > 0;
            }
            if (supported) checkNumber(r,"se_ratio",Math.sqrt(fit.proportionCovariance()[j][j])*sd/freq);
            else assertEquals("NA",r.get("se_ratio"));
        }
    }

    @Test void joinsPanelsInGenomeOrderAndUsesTheCompleteCommonReference() throws IOException {
        prepare(SINGLE + "other\tother.tsv.gz\n");
        trait("other.tsv.gz", i -> i % 4 != 0);
        run(0, false, "--audit-variants", "yes");
        assertEquals(2, rows("estimates.tsv").size());
        // M uses strictly common variants, while LD-score SNPs with MAF <= .05 can still be fitted.
        assertEquals(176, counts(false)[0]);
        checkFit(1, "height", false, null, i -> i != 37);
        checkFit(2, "other", false, null, i -> i != 37 && i % 4 != 0);
        var ids = rows("trait-1/snps.tsv").stream().map(r -> r.get("SNP")).toList();
        assertEquals(IntStream.range(0, ROWS).filter(i -> i != 37)
                .mapToObj(LdscStratifiedPanelsTest::id).toList(), ids);
    }

    @Test void usesAllVariantsWithoutFrequencyInputAndExcludesChisqEquality() throws IOException {
        prepare(SINGLE);
        Files.delete(dir.resolve("freq.frq"));
        Files.delete(dir.resolve("base.l2.M_5_50"));
        Files.delete(dir.resolve("target.l2.M_5_50"));
        run(0, true, "--chisq-max", "25", "--intercept-h2", "1");
        checkFit(1, "height", true, 1.0, i -> i != 37 && i != 70 && i != 80);
        assertFalse(Files.exists(output("trait-1/snps.tsv")));
    }

    @Test void mixedBatchKeepsValidEstimateWithOriginalOrdinal() throws IOException {
        prepare("trait\tfile\nmissing\tmissing.tsv\ninvalid\tbad.tsv\nheight\theight.tsv\n");
        write("bad.tsv", "SNP\tZ\tN\nrs1\tNaN\t1000\n");
        run(2, false);
        var log = Files.readString(output("WARNINGS.md"));
        assertTrue(log.contains("FAIL2") && log.contains("SKIP3"), log);
        assertEquals(List.of("SKIP3", "FAIL2", "OK"),
                rows("traits.tsv").stream().map(r -> r.get("status")).toList());
        var state = JsonParser.parseString(Files.readString(output("analysis-status.json"))).getAsJsonObject();
        assertEquals("partial", state.get("status").getAsString());
        assertEquals(1, rows("estimates.tsv").size());
        assertFalse(Files.exists(output("trait-1")));
        assertFalse(Files.exists(output("trait-2")));
        checkFit(3, "height", false, null, i -> i != 37);
    }

    @Test void missingTraitDoesNotInvalidateAnotherFit() throws IOException {
        prepare(SINGLE + "missing\tabsent.tsv\n");
        run(3, false);
        assertEquals("SKIP3", rows("traits.tsv").get(1).get("status"));
        assertFalse(Files.exists(output("trait-2")));
        checkFit(1, "height", false, null, i -> i != 37);
    }

    private void sharedFailure(int exit, String... extra) throws IOException {
        run(exit, false, extra);
        var warnings = Files.readString(output("WARNINGS.md"));
        assertTrue(warnings.contains(exit == 3 ? "SKIP3" : "FAIL2"), warnings);
        var state = JsonParser.parseString(Files.readString(output("analysis-status.json"))).getAsJsonObject();
        assertEquals(exit, state.get("exit_code").getAsInt());
        assertFalse(Files.exists(output("trait-1")));
        assertFalse(Files.exists(output("estimates.tsv")));
    }

    @Test void barePartitionedCommandShowsNativeHelp() {
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log, true, StandardCharsets.UTF_8)) {
            assertEquals(0, LdscToolsCli.run(new String[]{"partitioned"}, stream, stream));
        }
        assertTrue(log.toString(StandardCharsets.UTF_8).contains("--ref-ld-chr"));
    }

    @Test void genericScoreCannotPoolDifferentAnnotationNamesAcrossChromosomes() throws IOException {
        String prefix = dir.resolve("panel.@").toString();
        write("panel.1.annot", "CHR SNP BP open\n1 rs1 100 1\n");
        write("panel.2.annot", "CHR SNP BP coding\n2 rs2 200 1\n");
        var plan = LdscStratifiedPlan.parse(Map.of("ref-ld-chr", prefix, "w-ld", "wt",
                "not-m-5-50", "true", "overlap-annot", "true"));
        var error = assertThrows(IOException.class, () -> LdscStratifiedAnnotations.load(
                plan, new LdscStratifiedPlan.Inputs(), List.of(List.of("L2")), new double[]{2},
                new int[]{0}, new long[0], Map.of(), new HashMap<>(), new ArrayList<>()));
        assertTrue(error.getMessage().contains("Annotation names or order differ"), error.getMessage());
    }

    @Test void absentSplitPanelSkipsSharedFit() throws IOException {
        prepare(SINGLE);
        sharedFailure(3, "--ref-ld-chr", dir.resolve("base.@") + "," + dir.resolve("target.@"));
    }

    @ParameterizedTest
    @ValueSource(strings = {"freq.frq", "target.annot.gz", "base.l2.M_5_50", "wt.l2.ldscore"})
    void missingSharedPrerequisitesNeverFallBack(String name) throws IOException {
        prepare(SINGLE);
        Files.delete(dir.resolve(name));
        sharedFailure(3);
    }

    @Test void directoryInPlaceOfRequiredTableIsNotReadableInput() throws IOException {
        prepare(SINGLE);
        var file = dir.resolve("wt.l2.ldscore");
        Files.delete(file);
        Files.createDirectory(file);
        sharedFailure(3);
    }

    @Test void rejectsReferenceCountsInconsistentWithCommonAnnotations() throws IOException {
        prepare(SINGLE);
        write("target.l2.M_5_50", "1\n");
        sharedFailure(2);
    }

    @Test void changingFrequencyMaskCannotSilentlyInvalidateCounts() throws IOException {
        prepare(SINGLE);
        var file = dir.resolve("freq.frq");
        write("freq.frq", Files.readString(file).replace("rs2 A C 0.05", "rs2 A C 0.30"));
        sharedFailure(2);
    }

    @ParameterizedTest
    @ValueSource(strings = {"duplicate", "shuffled", "wrongID", "wrongBP", "nonfinite", "weightBP", "frequencyID"})
    void rejectsInvalidSnpJoins(String kind) throws IOException {
        prepare(SINGLE);
        String input = switch (kind) {
            case "weightBP" -> "wt.l2.ldscore";
            case "frequencyID" -> "freq.frq";
            default -> "target.l2.ldscore";
        };
        var data = Files.readAllLines(dir.resolve(input));
        String first = data.get(1);
        switch (kind) {
            case "duplicate" -> data.set(2, first);
            case "shuffled" -> java.util.Collections.swap(data, 1, 2);
            case "wrongID", "frequencyID" -> data.set(1, first.replace("rs1", "rs_extra"));
            case "wrongBP", "weightBP" -> data.set(1, first.replace("1000", "999"));
            case "nonfinite" -> data.set(1, first.substring(0, first.lastIndexOf('\t') + 1) + "NaN");
            default -> fail(kind);
        }
        write(input, String.join("\n", data) + "\n");
        sharedFailure(2);
    }

    @Test void rankDeficiencyCannotProduceSpuriousCoefficientTable() throws IOException {
        prepare(SINGLE);
        var data = new StringBuilder("CHR\tSNP\tBP\tpeakL2\n");
        for (int i = 0; i < ROWS; i++) data.append(chromosome(i)).append('\t').append(id(i))
                .append('\t').append(bp(i)).append('\t').append(scores(i)[1]).append('\n');
        write("target.l2.ldscore", data);
        run(2, false);
        assertTrue(Files.readString(output("WARNINGS.md")).contains("FAIL2"));
        assertFalse(Files.exists(output("trait-1")));
        if (Files.exists(output("estimates.tsv"))) assertTrue(rows("estimates.tsv").isEmpty());
    }

    @Test void existingOutputIsNeverReplaced() throws IOException {
        prepare(SINGLE);
        run(0, false);
        byte[] content = Files.readAllBytes(output("estimates.tsv"));
        run(2, true, "--intercept-h2", "1");
        assertArrayEquals(content, Files.readAllBytes(output("estimates.tsv")));
    }
}
