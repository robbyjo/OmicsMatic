/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.UUID;
import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import static java.nio.charset.StandardCharsets.UTF_8;
import static org.junit.jupiter.api.Assertions.*;

final class PlinkSexCheckCliTest {
    @TempDir Path dir;
    private static final String FAM = """
            F a 0 0 1 1
            F b 0 0 2 2
            F c a b 2 1
            G a 0 0 0 2
            G z 0 0 2 1
            """;
    private static final String HEADER = "FID IID PEDSEX SNPSEX STATUS";
    private static final String X = "23 x1 0 3000000 A G\n23 x2 0 4000000 A G\n";
    private static final String Y = "24 y1 0 5000000 A G\n24 y2 0 6000000 A G\n";

    private Path data(String ext) { return dir.resolve("test." + ext); }

    // Raw BED codes in FAM order. 0=A1/A1, 1=missing, 2=heterozygous, 3=A2/A2.
    private static void panel(Path prefix, String fam, String bim, String... rows) throws IOException {
        int n = (int)fam.lines().count();
        assertEquals(rows.length, bim.lines().count());
        var bytes = new ByteArrayOutputStream();
        bytes.write(new byte[]{0x6c, 0x1b, 1});
        for (String row : rows) {
            assertEquals(n, row.length());
            byte[] packed = new byte[(n+3)/4];
            for (int i = 0; i < n; i++) packed[i/4] |= (byte)((row.charAt(i)-'0') << (2*(i%4)));
            bytes.write(packed);
        }
        Files.writeString(Path.of(prefix+".fam"), fam);
        Files.writeString(Path.of(prefix+".bim"), bim);
        Files.write(Path.of(prefix+".bed"), bytes.toByteArray());
    }

    @BeforeEach void setUp() throws IOException {
        panel(dir.resolve("test"), FAM, X+Y, "02331", "20131", "31213", "01121");
    }

    private Path run(int expected, String build, String... extra) throws Exception {
        Path out = dir.resolve(UUID.randomUUID().toString());
        var args = new ArrayList<>(List.of("--task", "check-sex", "--bfile", dir.resolve("test").toString(),
                "--genome-build", build, "--out", out.toString(), "--no-config", "--no-log"));
        args.addAll(List.of(extra));
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log, true, UTF_8)) {
            assertEquals(expected, PlinkToolsCli.run(args.toArray(String[]::new), stream, stream),
                    () -> log.toString(UTF_8));
        }
        String status = Files.readString(out.resolve("analysis-status.json")).replaceAll("\\s+", "");
        assertTrue(status.contains("\"exit_code\":"+expected), status);
        for (String name : List.of("plink.sexcheck", "samples.tsv", "variants.tsv"))
            assertEquals(expected == 0, Files.isRegularFile(out.resolve(name)), name);
        if (expected != 0) {
            String code = expected == 3 ? "SKIP3" : "FAIL2";
            assertTrue(log.toString(UTF_8).contains(code), log.toString(UTF_8));
            assertFalse(log.toString(UTF_8).contains("privateToken"));
            try (var files=Files.list(out)) {
                for (Path p:files.filter(Files::isRegularFile).toList())
                    assertFalse(Files.readString(p).contains("privateToken"),p.getFileName().toString());
            }
            assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(code));
            try (var files = Files.list(out)) {
                assertFalse(files.anyMatch(p -> p.getFileName().toString().endsWith(".tsv")));
            }
        }
        return out;
    }

    private static List<String[]> report(Path out, String columns) throws IOException {
        var lines = Files.readAllLines(out.resolve("plink.sexcheck"));
        assertEquals(HEADER+" "+columns, lines.get(0).strip().replaceAll("\\s+", " "));
        return lines.stream().skip(1).map(s -> s.strip().split("\\s+")).toList();
    }

    private static void check(String[] row, String firstFive, double f, int yCount) {
        assertEquals(yCount < 0 ? 6 : 7, row.length);
        assertEquals(firstFive, String.join(" ", List.of(row).subList(0, 5)));
        if (Double.isNaN(f)) assertTrue(row[5].equalsIgnoreCase("nan"), row[5]);
        else assertEquals(f, Double.parseDouble(row[5]), 0.0005);
        if (yCount >= 0) assertEquals(yCount, Integer.parseInt(row[6]));
    }

    @Test void xUsesHaploidMaleFounderFrequencyButStillCountsTheMaleHeterozygote() throws Exception {
        var rows = report(run(0, "split"), "F");
        assertEquals(5, rows.size());
        // x1 has 3 A2 among 5 founder alleles. At x2 the male het contributes
        // no reference alleles. G/a has unknown sex and contributes two at both.
        // D = 2*(3/5)*(2/5) + 2*(2/4)*(2/4) = 49/50.
        check(rows.get(0), "F a 1 2 PROBLEM", -1.0/49, -1);
        check(rows.get(1), "F b 2 2 OK", -1.0/49, -1);
        check(rows.get(2), "F c 2 1 PROBLEM", 1, -1);
        check(rows.get(3), "G a 0 1 PROBLEM", 1, -1);
        check(rows.get(4), "G z 2 0 PROBLEM", Double.NaN, -1);
        var all = report(run(0, "split", "--nonfounders", "true"), "F");
        // The nonfounder contributes two A2 at x1, changing D to 89/98.
        check(all.get(1), "F b 2 2 OK", -9.0/89, -1);
    }

    @Test void ycountCanVetoEitherXCallButNeverReplacesAnAbsentXScore() throws Exception {
        var rows = report(run(0, "GRCh38", "--mode", "ycount"), "F YCOUNT");
        check(rows.get(0), "F a 1 0 PROBLEM", -1.0/49, 2);
        check(rows.get(1), "F b 2 2 OK", -1.0/49, 0);
        check(rows.get(2), "F c 2 1 PROBLEM", 1, 1);
        check(rows.get(3), "G a 0 1 PROBLEM", 1, 1);
        check(rows.get(4), "G z 2 0 PROBLEM", Double.NaN, 1);
        var limited = report(run(0, "GRCh38", "--mode", "ycount",
                "--female-max-y", "2", "--male-min-y", "2"), "F YCOUNT");
        check(limited.get(0), "F a 1 2 PROBLEM", -1.0/49, 2);
        check(limited.get(2), "F c 2 0 PROBLEM", 1, 1);
    }

    @Test void yOnlyCountsAllCalledYGenotypesAndAllowsAnAmbiguousGap() throws Exception {
        panel(dir.resolve("test"), FAM, Y, "31213", "01121");
        var rows = report(run(0, "split", "--mode", "y-only"), "YCOUNT");
        assertEquals(List.of("F a 1 1 OK 2", "F b 2 2 OK 0", "F c 2 1 PROBLEM 1",
                        "G a 0 1 PROBLEM 1", "G z 2 1 PROBLEM 1"),
                rows.stream().map(r -> String.join(" ", r)).toList());
        var gap = report(run(0, "split", "--mode", "y-only",
                "--female-max-y", "0", "--male-min-y", "2"), "YCOUNT");
        assertEquals("F a 1 1 OK 2", String.join(" ", gap.get(0)));
        assertEquals("F c 2 0 PROBLEM 1", String.join(" ", gap.get(2)));
        assertEquals("G a 0 0 PROBLEM 1", String.join(" ", gap.get(3)));
    }

    @Test void fBoundariesAreStrictAndMoveWithTheRequestedThresholds() throws Exception {
        String fam = "F a 0 0 2 1\nF b 0 0 2 1\nF c 0 0 2 2\nF d 0 0 2 2\n";
        var bim = new StringBuilder();
        var calls = new String[10];
        for (int j = 0; j < 10; j++) {
            bim.append("X v").append(j).append(" 0 ").append(3000000+j).append(" A G\n");
            calls[j] = j == 0 ? "2032" : j < 5 ? "0232" : "0033";
        }
        panel(dir.resolve("test"), fam, bim.toString(), calls);
        // Four of eight founder alleles at every site. Exactly 1 and 4 hets out of 10.
        var rows = report(run(0, "split", "--mode", "x"), "F");
        check(rows.get(0), "F a 2 0 PROBLEM", .8, -1);
        check(rows.get(1), "F b 2 0 PROBLEM", .2, -1);
        var shifted = report(run(0, "split", "--female-max-f", ".20001", "--male-min-f", ".79999"), "F");
        check(shifted.get(0), "F a 2 1 PROBLEM", .8, -1);
        check(shifted.get(1), "F b 2 2 OK", .2, -1);
    }

    @Test void inclusiveParBoundariesForEachBuildIgnoreOutsideMarkers() throws Exception {
        var builds = List.of("NCBI36", "GRCh37", "GRCh38");
        int[] left = {2709521, 2699520, 2781479};
        int[] right = {154584237, 154931044, 155701383};
        for (int i = 0; i < builds.size(); i++) {
            String bim = "X left 0 "+left[i]+" A G\nX first 0 "+(left[i]+1)+" A G\n"
                    +"X last 0 "+(right[i]-1)+" A G\nX right 0 "+right[i]+" A G\n";
            panel(dir.resolve("test"), FAM, bim, "02330", "02331", "20131", "02330");
            var rows = report(run(0, builds.get(i)), "F");
            check(rows.get(0), "F a 1 2 PROBLEM", -1.0/49, -1);
            check(rows.get(4), "G z 2 0 PROBLEM", Double.NaN, -1);
        }
    }

    @Test void markerSubsetAndExternalFrequenciesChangeTheExpectedHeterozygosity() throws Exception {
        Path freq = Files.writeString(data("frq"), "CHR SNP A1 A2 MAF NCHROBS\n"
                +"23 x1 G A 0.5 20\n23 x2 A G 0.5 20\n");
        var rows = report(run(0, "split", "--read-freq", freq.toString()), "F");
        check(rows.get(1), "F b 2 2 OK", 0, -1);
        Path extract = Files.writeString(data("extract"), "x1\n");
        var one = report(run(0, "split", "--extract", extract.toString()), "F");
        check(one.get(0), "F a 1 1 OK", 1, -1);
        check(one.get(1), "F b 2 2 OK", -13.0/12, -1);
        Files.writeString(freq, "CHR SNP A1 A2 MAF NCHROBS\n23 x1 T C 0.5 20\n23 x2 A G 0.5 20\n");
        run(2, "split", "--read-freq", freq.toString());
    }

    @Test void noFounderCallsUsesHalfFrequencyWhileAllMissingAndFixedMarkersAreIgnored() throws Exception {
        panel(dir.resolve("test"), FAM, X+"23 fixed 0 5000000 A G\n", "11211", "11111", "33333");
        var rows = report(run(0, "split"), "F");
        check(rows.get(2), "F c 2 2 OK", -1, -1);
        check(rows.get(1), "F b 2 0 PROBLEM", Double.NaN, -1);
    }

    @Test void missingChromosomeHandlingDependsOnMode() throws Exception {
        panel(dir.resolve("test"), FAM, X, "02331", "20131");
        var rows = report(run(0, "split", "--mode", "ycount"), "F YCOUNT");
        check(rows.get(1), "F b 2 2 OK", -1.0/49, 0);
        run(2, "split", "--mode", "y-only");
        panel(dir.resolve("test"), FAM, Y, "31213", "01121");
        run(2, "split");
        panel(dir.resolve("test"), FAM, X, "00000", "11111");
        run(2, "split");
    }

    @Test void invalidOptionsAndExceededWorkBoundPublishNoResults() throws Exception {
        run(2, "split", "--female-max-f", ".7", "--male-min-f", ".6");
        run(2, "split", "--mode", "y-only", "--female-max-y", "1", "--male-min-y", "1");
        run(2, "split", "--maximum-cells", "1");
        Path reported = Files.writeString(data("sex"), "FID\tIID\tSEX\nF\ta\t1\nF\ta\t2\n");
        run(2, "split", "--p210-sex", reported.toString());
        run(2, "split", "--mode", "ycount", "--p210-sex", reported.toString());
    }

    @Test void missingInputsSkipAndMalformedGenotypesFail() throws Exception {
        run(3, "split", "--read-freq", data("missing.frq").toString());
        run(3, "split", "--extract", data("missing.list").toString());
        Files.write(data("bed"), new byte[]{0x6c, 0x1b, 1, 0});
        run(2, "split");
        Files.delete(data("bed"));
        run(3, "split");
    }

    @Test void sparkPreservesOrderDeduplicatesAndChecksTheWholeCohort() throws Exception {
        StringBuilder samples=new StringBuilder();
        StringBuilder values=new StringBuilder("FID IID O(HOM) E(HOM) N(NM) F\n");
        for (int i=0;i<24;i++) {
            samples.append("F i").append(i).append(" 0 0 ").append(i==22 || i==1 ? 2 : 1).append(" 1\n");
            int id=23-i;
            values.append("F i").append(id).append(id==22 ? " 1" : " 99").append(" 75 100 0\n");
        }
        panel(dir.resolve("test"),samples.toString(),"23 v 0 3000000 A C\n","0".repeat(12)+"3".repeat(12));
        Path het=dir.resolve("test.het");
        Files.writeString(het,values.toString());
        Path result=run(0,"GRCh37","--spark-het",het.toString());
        assertEquals(List.of("FID\tIID","F\ti22","F\ti1"),Files.readAllLines(result.resolve("spark-flagged.tsv")));
        var review=Files.readAllLines(result.resolve("spark-review.tsv"));
        assertTrue(review.get(2).endsWith("\tOUTLIER\tPROBLEM"));
        Files.writeString(het,values.toString().replace("i23 99 75 100 0","i23 0 0 0 nan"));
        result=run(0,"GRCh37","--spark-het",het.toString());
        assertEquals(List.of("FID\tIID","F\ti1","F\ti22"),Files.readAllLines(result.resolve("spark-flagged.tsv")));
        assertTrue(Files.readString(result.resolve("WARNINGS.md")).contains("unresolved"));
        Files.writeString(het,values.toString().replace("i23 ","i21 "));
        run(2,"GRCh37","--spark-het",het.toString());
    }

    @Test void duplicateSampleDiagnosticOmitsTheIdentifier() throws Exception {
        Files.writeString(data("fam"),FAM.replace("F a ","F privateToken ").replace("F b ","F privateToken "));
        Path failure=run(2,"GRCh37");
        assertTrue(Files.readString(failure.resolve("WARNINGS.md")).contains("Duplicate FID/IID in FAM at sample 2"));
    }

    @Test void invalidSparkCountReportsOnlyTheLocation() throws Exception {
        Files.writeString(data("het"),"FID IID O(HOM) E(HOM) N(NM) F\nF a privateToken 0 100 0\n");
        Path failure=run(2,"GRCh37","--spark-het",data("het").toString());
        assertTrue(Files.readString(failure.resolve("WARNINGS.md")).contains("--spark-het at row 2"));
    }

    @Test void reportFormattingUsesFourSignificantDigitsWithEvenTies() {
        assertEquals("0.1234",PlinkSexCheckCli.reportF(.12345));
        assertEquals("-0.1236",PlinkSexCheckCli.reportF(-.12355));
        assertEquals("1e-05",PlinkSexCheckCli.reportF(.00001));
        assertEquals("nan",PlinkSexCheckCli.reportF(Double.NaN));
    }

    @Test void ricopiliConsumesTheNativeSixColumnReportWithoutEditingTheInputCohort() throws Exception {
        String fam = "F a 0 0 1 1\nF b 0 0 2 2\nF c 0 0 1 2\nF d 0 0 2 1\n";
        panel(dir.resolve("test"), fam, "23 x 0 3000000 A C\n", "2203");
        Path sex = run(0, "GRCh37").resolve("plink.sexcheck");
        Path autosomes = dir.resolve("autosomes");
        var bim = new StringBuilder();
        String[] rows = new String[10];
        for (int j = 0; j < rows.length; j++) {
            bim.append("1 r").append(j).append(" 0 ").append(j+1).append(" A C\n");
            rows[j] = j < 4 ? "2203" : "0322";
        }
        panel(autosomes, fam, bim.toString(), rows);
        Path out = dir.resolve("ricopili");
        String[] args = {"ipsych", "--bfile", autosomes.toString(), "--sexcheck", sex.toString(),
                "--sex-action", "flag", "--out", out.toString()};
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log, true, UTF_8)) {
            assertEquals(0, RicopiliCli.run(args, stream, stream), () -> log.toString(UTF_8));
        }
        var people = Files.readAllLines(out.resolve("samples.tsv"));
        assertTrue(people.get(1).endsWith("\tdiscordant\tkeep"), people.get(1));
        assertTrue(people.get(4).endsWith("\tdiscordant\tkeep"), people.get(4));
        assertEquals(fam.lines().toList(), Files.readAllLines(out.resolve("qc.fam")));
        assertEquals(fam, Files.readString(data("fam")));
    }
}
