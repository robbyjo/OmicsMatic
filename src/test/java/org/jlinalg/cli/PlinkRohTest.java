/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.stream.IntStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.CsvSource;
import org.junit.jupiter.params.provider.ValueSource;

class PlinkRohTest {
    @TempDir Path root;
    private int attempt;

    private Path input(String extension) {
        return root.resolve("synthetic cohort" + extension);
    }

    // Each string describes one person. BED codes 0,1,2,3 represent AA, missing, AG, GG.
    private void panel(int[] bp, String... people) throws IOException {
        var fam = new StringBuilder();
        for (int j = 0; j < people.length; ++j) {
            assertEquals(bp.length, people[j].length());
            fam.append("F").append(j + 1).append(" person 0 0 1 -9\n");
        }
        var bim = new StringBuilder();
        int stride = (people.length + 3) / 4;
        byte[] bed = new byte[3 + bp.length * stride];
        bed[0] = 0x6c;
        bed[1] = 0x1b;
        bed[2] = 1;
        for (int i = 0; i < bp.length; ++i) {
            bim.append("1 m").append(i + 1).append(" 0 ").append(bp[i]).append(" A G\n");
            for (int j = 0; j < people.length; ++j) {
                int value = "A.HG".indexOf(people[j].charAt(i));
                assertTrue(value >= 0);
                bed[3 + i * stride + j / 4] |= (byte) (value << (2 * (j % 4)));
            }
        }
        Files.writeString(input(".fam"), fam);
        Files.writeString(input(".bim"), bim);
        Files.write(input(".bed"), bed);
    }

    private void panel(String... people) throws IOException {
        panel(IntStream.range(0, people[0].length()).map(i -> 1 + i * 1000).toArray(), people);
    }

    private Path invoke(int expected, String... flags) {
        Path out = root.resolve("new result " + ++attempt);
        var args = new ArrayList<>(List.of("--task", "roh", "--bfile", input("").toString(), "--out", out.toString()));
        args.addAll(List.of(flags));
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log, true, StandardCharsets.UTF_8)) {
            int exit = PlinkToolsCli.run(args.toArray(String[]::new), stream, stream);
            assertEquals(expected, exit, () -> log.toString(StandardCharsets.UTF_8));
        }
        return out;
    }

    private static List<String[]> table(Path dir, String name, String columns) throws IOException {
        List<String> lines = Files.readAllLines(dir.resolve(name + ".tsv"));
        assertEquals(columns.replace(' ', '\t'), lines.get(0));
        var rows = lines.stream().skip(1).map(line -> line.split("\t", -1)).toList();
        int width = columns.split(" ").length;
        for (String[] row : rows) assertEquals(width, row.length);
        return rows;
    }

    private record Report(List<String[]> segments, List<String[]> samples, List<String[]> markers) {
        List<String> spans() {
            return segments.stream().map(row -> row[3] + "-" + row[4]).toList();
        }
    }

    private Report read(Path out) throws IOException {
        var report = new Report(
                table(out, "segments", "FID IID CHR SNP1 SNP2 POS1 POS2 BP KB NSNP DENSITY HOM HET MISSING PHOM PHET"),
                table(out, "samples", "FID IID NSEG TOTAL_KB MEAN_KB TOTAL_MB"),
                table(out, "markers", "CHR SNP BP NSEG"));
        assertTrue(Files.isRegularFile(out.resolve("WARNINGS.md")));
        String status = Files.readString(out.resolve("analysis-status.json"));
        assertFalse(status.isBlank());
        assertEquals(report.segments.isEmpty(), status.contains("NO_RESULT"), status);
        return report;
    }

    private Report scan(String... changes) throws IOException {
        var args = new LinkedHashMap<String, String>();
        args.put("--homozyg-snp", "3");
        args.put("--homozyg-kb", "1");
        args.put("--homozyg-window-snp", "3");
        args.put("--homozyg-window-het", "0");
        args.put("--homozyg-window-missing", "0");
        for (int i = 0; i < changes.length; i += 2) args.put(changes[i], changes[i + 1]);
        var flags = new ArrayList<String>();
        args.forEach((key, value) -> { flags.add(key); flags.add(value); });
        return read(invoke(0, flags.toArray(String[]::new)));
    }

    private static void number(String value, double expected) {
        assertEquals(expected, Double.parseDouble(value), 1e-10);
    }

    @Test void defaultsAcceptAnInclusiveMegabaseAndUseAllMarkersInCallFractions() throws IOException {
        int[] bp = IntStream.range(0, 100).map(i -> 1 + i * 999999 / 99).toArray();
        panel(bp, "H....." + "A".repeat(93) + "H");
        Report r = read(invoke(0));
        assertEquals(List.of("m1-m100"), r.spans());
        String[] s = r.segments.get(0);
        assertArrayEquals(new String[]{"F1", "person", "1", "m1", "m100", "1", "1000000", "1000000"},
                Arrays.copyOf(s, 8));
        number(s[8], 1000);
        assertEquals("100", s[9]);
        number(s[10], 10);
        assertArrayEquals(new String[]{"93", "2", "5"}, Arrays.copyOfRange(s, 11, 14));
        number(s[14], .93);
        number(s[15], .02);
        assertEquals(100, r.markers.size());
        assertEquals(1, r.samples.size());
        number(r.samples.get(0)[5], 1);
        assertTrue(read(invoke(0, "--homozyg-snp", "101")).segments.isEmpty());
        assertTrue(read(invoke(0, "--homozyg-kb", "1001")).segments.isEmpty());
    }

    @Test void countsUseTheFamilyAndIndividualPairAcrossPackedByteBoundaries() throws IOException {
        panel("AAAAAAAA", "HHHHHHHH", "........", "AHAHAHAH", "GGGGGGGG");
        Report r = scan();
        assertEquals(5, r.samples.size());
        assertEquals(List.of("F1", "F5"), r.segments.stream().map(s -> s[0]).sorted().toList());
        for (int i = 0; i < 5; ++i) {
            String[] sample = r.samples.get(i);
            assertEquals("F" + (i + 1), sample[0]);
            assertEquals("person", sample[1]);
            boolean hasRun = i == 0 || i == 4;
            assertEquals(hasRun ? "1" : "0", sample[2]);
            number(sample[3], hasRun ? 7.001 : 0);
        }
        assertEquals(8, r.markers.size());
        for (int i = 0; i < 8; ++i) {
            assertArrayEquals(new String[]{"1", "m" + (i + 1), Integer.toString(1 + i * 1000), "2"},
                    r.markers.get(i));
        }
    }

    @Test void minLengthAndDensityBothIncludeTheLastBase() throws IOException {
        panel(new int[]{1, 1000, 2000, 3000, 5000}, "AAAAA");
        assertEquals(List.of("m1-m5"), scan("--homozyg-kb", "5", "--homozyg-density", "1").spans());
        panel(new int[]{1, 1000, 2000, 3000, 4999}, "AAAAA");
        assertTrue(scan("--homozyg-kb", "5").segments.isEmpty());
        panel(new int[]{1, 1000, 2000, 3000, 5001}, "AAAAA");
        assertTrue(scan("--homozyg-density", "1").segments.isEmpty());
    }

    @Test void gapsAtTheLimitPassButOneExtraBaseStartsANewRun() throws IOException {
        panel(new int[]{1, 1001, 2001, 3002, 3502, 4002}, "AAAGGG");
        Report r = scan("--homozyg-gap", "1");
        assertEquals(List.of("m1-m3", "m4-m6"), r.spans());
        String[] totals = r.samples.get(0);
        assertEquals("2", totals[2]);
        number(totals[3], 3.002);
        number(totals[4], 1.501);
        number(totals[5], .003002);
    }

    @Test void eachChromosomeStartsANewScanAndTheLastOneIsFlushed() throws IOException {
        panel(new int[]{1, 1001, 2001, 1, 1001, 2001}, "AAAAAA");
        var variants = Files.readAllLines(input(".bim"));
        for (int i = 3; i < variants.size(); i++) variants.set(i, "22" + variants.get(i).substring(1));
        Files.write(input(".bim"), variants);
        Report r = scan();
        assertEquals(List.of("m1-m3", "m4-m6"), r.spans());
        assertEquals(List.of("1", "22"), r.segments.stream().map(s -> s[2]).toList());
        assertTrue(scan("--homozyg-snp", "4").segments.isEmpty());
        assertTrue(scan("--homozyg-window-snp", "4").segments.isEmpty());
    }

    @ParameterizedTest
    @CsvSource({"0.25,6,8", "0.5,5,9", "0.5001,4,10", "0.75,4,10", "1,3,11"})
    void eligibilityUsesAllOverlappingWindowsAndFewerAtEdges(String threshold, int end, int start)
            throws IOException {
        panel("AAAAAAHGGGGGG");
        Report r = scan("--homozyg-window-snp", "4", "--homozyg-window-threshold", threshold);
        assertEquals(List.of("m1-m" + end, "m" + start + "-m13"), r.spans());
        for (int i = 1; i <= 13; ++i) {
            assertEquals(i <= end || i >= start ? "1" : "0", r.markers.get(i - 1)[3]);
        }
    }

    @Test void segmentCapCanRestartAtTheHeterozygoteThatExceedsTheLimit() throws IOException {
        panel("AAAHAAAHAAA");
        assertEquals(List.of("m1-m11"), scan("--homozyg-window-het", "1").spans());
        Report one = scan("--homozyg-window-het", "1", "--homozyg-het", "1");
        assertEquals(List.of("m1-m7", "m8-m11"), one.spans());
        assertTrue(one.segments.stream().allMatch(s -> s[12].equals("1")));
        assertEquals(List.of("m1-m3", "m5-m7", "m9-m11"),
                scan("--homozyg-window-het", "1", "--homozyg-het", "0").spans());
    }

    @Test void missingAllowanceAppliesPerWindowIndependentlyOfHeterozygotes() throws IOException {
        panel("AAA.AH.AAA");
        assertEquals(List.of("m1-m3", "m8-m10"), scan().spans());
        Report r = scan("--homozyg-window-het", "1", "--homozyg-window-missing", "1");
        assertEquals(List.of("m1-m10"), r.spans());
        assertArrayEquals(new String[]{"7", "1", "2"}, Arrays.copyOfRange(r.segments.get(0), 11, 14));
    }

    @Test void mafUsesFoundersAndScansRetainedMarkersInOriginalOrder() throws IOException {
        panel("AAAAAAA", "GGHAHGG", "HHAAAHH");
        Files.writeString(input(".fam"), "F dad 0 0 1 -9\nF mom 0 0 2 -9\nF kid dad mom 2 -9\n");
        // m3 and m5 have founder MAF 1/4 but all-sample MAF 1/6. m4 is monomorphic.
        Report r = scan("--maf", "0.25");
        assertEquals(List.of("m1", "m2", "m3", "m5", "m6", "m7"),
                r.markers.stream().map(m -> m[1]).toList());
        assertEquals(List.of("m1-m7"), r.spans());
        assertEquals("dad", r.segments.get(0)[1]);
        assertEquals("6", r.segments.get(0)[9]);
        assertEquals("6001", r.segments.get(0)[7]);
        assertEquals(3, r.samples.size());
        assertEquals("kid", r.samples.get(2)[1]);
    }

    @Test void allMissingFounderCallsSurviveMafWhileCalledMonomorphicMarkersDoNot() throws IOException {
        panel("AAA.AAAA", "GGG.GGGA");
        Report r = scan("--maf", "0.05");
        assertEquals(List.of("m1", "m2", "m3", "m4", "m5", "m6", "m7"),
                r.markers.stream().map(m -> m[1]).toList());
        assertEquals("0", r.markers.get(3)[3]);
        assertEquals(4, r.segments.size());
        assertEquals("2", r.markers.get(4)[3]);
    }

    @Test void noPassingWindowsStillReportsEverySampleAndMarker() throws IOException {
        panel("HHHHHHH", ".......");
        Report r = scan();
        assertTrue(r.segments.isEmpty());
        assertEquals(2, r.samples.size());
        assertEquals(7, r.markers.size());
        assertTrue(r.samples.stream().allMatch(s -> s[2].equals("0")));
        assertTrue(r.markers.stream().allMatch(m -> m[3].equals("0")));
    }

    private void problem(int expected) throws IOException {
        Path out = invoke(expected);
        String warnings = Files.readString(out.resolve("WARNINGS.md"));
        assertTrue(warnings.contains(expected == 3 ? "SKIP3" : "FAIL2"), warnings);
        assertFalse(Files.readString(out.resolve("analysis-status.json")).isBlank());
        for (String file : List.of("segments.tsv", "samples.tsv", "markers.tsv")) {
            assertFalse(Files.exists(out.resolve(file)), file);
        }
    }

    @ParameterizedTest
    @ValueSource(strings = {".bed", ".bim", ".fam"})
    void missingMemberSkipsWithGuidance(String suffix) throws IOException {
        panel("AAAAA");
        Files.delete(input(suffix));
        problem(3);
    }

    @ParameterizedTest
    @ValueSource(strings = {"magic", "mode", "truncated", "extra"})
    void rejectsInvalidBedFilesWithoutPartialTables(String defect) throws IOException {
        panel("AAAAA", "GGGGG", "HHHHH", "AAAGG", "GGGAA");
        byte[] bed = Files.readAllBytes(input(".bed"));
        switch (defect) {
            case "magic" -> bed[0] = 0;
            case "mode" -> bed[2] = 0;
            case "truncated" -> bed = Arrays.copyOf(bed, bed.length - 1);
            case "extra" -> bed = Arrays.copyOf(bed, bed.length + 1);
            default -> fail(defect);
        }
        Files.write(input(".bed"), bed);
        problem(2);
        assertArrayEquals(bed, Files.readAllBytes(input(".bed")));
    }

    @ParameterizedTest
    @ValueSource(strings = {"family", "fields", "order", "chromosome", "position"})
    void rejectsMalformedMetadata(String defect) throws IOException {
        panel("AAAAA", "GGGGG");
        var bim = Files.readAllLines(input(".bim"));
        switch (defect) {
            case "family" -> Files.writeString(input(".fam"), "F a 0 0 1 -9\nF a 0 0 2 -9\n");
            case "fields" -> bim.set(1, "1 m2 0 1001 A");
            case "order" -> bim.set(2, "1 m3 0 200 A G");
            case "chromosome" -> bim.set(4, "23 m5 0 4001 A G");
            case "position" -> bim.set(4, "1 m5 0 NaN A G");
            default -> fail(defect);
        }
        Files.write(input(".bim"), bim);
        problem(2);
    }

    @Test void repeatedIdsRetainSeparateCoordinates() throws IOException {
        panel("AAAAA");
        var bim = Files.readAllLines(input(".bim"));
        bim.set(4, "1 m2 0 4001 A G");
        Files.write(input(".bim"), bim);
        var report = scan();
        assertEquals(List.of("m1-m2"), report.spans());
        assertArrayEquals(new String[]{"1", "m2", "1001", "1"}, report.markers.get(1));
        assertArrayEquals(new String[]{"1", "m2", "4001", "1"}, report.markers.get(4));
    }

    @ParameterizedTest
    @CsvSource({"GAG,1e-12", "GHG,0.2500000000005"})
    void mafToleranceScalesWithTheCutoff(String other, String cutoff) throws IOException {
        panel("AAA", other);
        var r = scan("--maf", cutoff);
        assertTrue(r.segments.isEmpty());
        assertEquals(List.of("m1", "m3"), r.markers.stream().map(m -> m[1]).toList());
    }

    @Test void roundedZeroHitRequirementIsVisible() throws IOException {
        panel("HHH", "HHH");
        Path out = invoke(0, "--homozyg-window-snp", "3", "--homozyg-window-het", "0",
                "--homozyg-snp", "3", "--homozyg-kb", "1", "--homozyg-window-threshold", "1e-10");
        assertEquals(2, read(out).segments.size());
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("zero required hits"));
    }

    @Test void allFilteredPanelIsAnError() throws IOException {
        panel("AAAAA", "AAAAA");
        Path out = invoke(2, "--maf", "0.05");
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("All variants"));
        assertFalse(Files.exists(out.resolve("segments.tsv")));
    }

    @Test void shortChromosomeUsesPlinkTailDenominator() throws IOException {
        panel("AAAAA");
        var r = scan("--homozyg-window-snp","4", "--homozyg-window-threshold","1", "--homozyg-snp","2");
        assertEquals(List.of("m1-m2", "m4-m5"), r.spans());
    }

    @Test void recipeAndDirectOverrideUseTheNativeCommand() throws IOException {
        panel("AAAAA");
        Path recipe = root.resolve("roh.json");
        Files.writeString(recipe, "{\"task\":\"roh\",\"homozyg-snp\":\"100\",\"homozyg-window-snp\":\"3\",\"homozyg-kb\":\"1\"}");
        Path out = root.resolve("from recipe");
        int code = JLinAlgCli.run(new String[]{"plink-tools", "--options-file", recipe.toString(),
                "--homozyg-snp", "3", "--bfile", input("").toString(), "--out", out.toString(),
                "--no-config", "--no-log"}, System.out, System.err);
        assertEquals(0, code);
        assertEquals(List.of("m1-m5"), read(out).spans());
        assertTrue(Files.readString(out.resolve("manifest.yaml")).contains("recipe_sha256"));
    }

    @ParameterizedTest
    @CsvSource({"snp,1", "kb,0", "gap,0", "density,0", "het,-1", "window-snp,1",
            "window-het,-1", "window-missing,-1", "window-threshold,0", "window-threshold,1.01",
            "window-threshold,NaN"})
    void rejectsInvalidLimits(String flag, String value) throws IOException {
        panel("AAAAA");
        Path out = invoke(2, "--homozyg-" + flag, value);
        assertFalse(Files.exists(out.resolve("segments.tsv")));
    }

    @ParameterizedTest
    @ValueSource(strings = {"-0.01", "0.51", "NaN", "Infinity"})
    void rejectsInvalidFrequencyFilters(String value) throws IOException {
        panel("AAAAA");
        Path out = invoke(2, "--maf", value);
        assertFalse(Files.exists(out.resolve("segments.tsv")));
    }
}
