/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.UUID;
import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static java.nio.charset.StandardCharsets.UTF_8;
import static org.junit.jupiter.api.Assertions.*;

final class PlinkProfileTest {
    @TempDir Path dir;

    private static final String BIM = "1 rsA 0 10 A G\n1 rsB 0 20 G T\n1 rsC 0 30 C T\n";
    private static final String MODEL = "rsA A 2\nrsB T -0.5\n";
    private Path prefix, weights;

    @BeforeEach void family() throws IOException {
        prefix = dir.resolve("family");
        Files.writeString(Path.of(prefix + ".fam"),
                "F A 0 0 1 -9\nF B 0 0 2 -9\nF C A B 2 -9\nG A 0 0 1 -9\n");
        Files.writeString(Path.of(prefix + ".bim"), BIM);
        // Variant-major 00/10/11/01 = A1 hom/heterozygote/A2 hom/missing, low bits first.
        // rsA counts A1 (A): 2,1,2,NA. rsB counts A2 (T): 1,2,NA,0.
        Files.write(Path.of(prefix + ".bed"), new byte[]{0x6c, 0x1b, 1, 0x48, 0x1e, 0x00});
        weights = Files.writeString(dir.resolve("weights.txt"), MODEL);
    }

    private Path run(int expected, String... extra) throws Exception {
        Path out = dir.resolve(UUID.randomUUID().toString());
        var args = new ArrayList<>(List.of("--task", "score", "--bfile", prefix.toString(),
                "--weights", weights.toString(), "--out", out.toString(), "--no-config", "--no-log"));
        args.addAll(List.of(extra));
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log, true, UTF_8)) {
            assertEquals(expected, PlinkToolsCli.run(args.toArray(String[]::new), stream, stream),
                    () -> log.toString(UTF_8));
        }
        if (expected != 0) {
            String code = expected == 3 ? "SKIP3" : "FAIL2";
            assertTrue(log.toString(UTF_8).contains(code), log.toString(UTF_8));
            assertFalse(Files.exists(out.resolve("scores.tsv")));
            if (expected == 3) assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(code));
        }
        return out;
    }

    private static Map<String,Map<String,String>> scores(Path out, String metric) throws IOException {
        var result = new LinkedHashMap<String,Map<String,String>>();
        try (var table = PhmTables.open(out.resolve("scores.tsv"))) {
            assertEquals(List.of("model", "FID", "IID", "CNT", "CNT2", "DENOM", metric, "status"),
                    table.getHeaderNames());
            for (var r : table) {
                assertTrue(r.isConsistent());
                assertFalse(r.get("model").isBlank());
                assertFalse(r.get("status").isBlank());
                assertNull(result.put(r.get("FID") + "/" + r.get("IID"), r.toMap()));
            }
        }
        return result;
    }

    private static void check(Map<String,String> row, int called, int named, int denominator, double value) {
        assertNotNull(row);
        assertEquals(called, Integer.parseInt(row.get("CNT")));
        assertEquals(named, Integer.parseInt(row.get("CNT2")));
        assertEquals(denominator, Integer.parseInt(row.get("DENOM")));
        String metric = row.containsKey("SCORE") ? "SCORE" : "SCORESUM";
        assertEquals(value, Double.parseDouble(row.get(metric)), 1e-10);
    }

    @Test void defaultAverageUsesFounderMeansAndScoresChildren() throws Exception {
        var s = scores(run(0), "SCORE");
        assertEquals(4, s.size());
        // Founder mean A dosage = (2+1)/2, T dosage = (1+2+0)/3.
        check(s.get("F/A"), 4, 3, 4, (4 - 0.5) / 4);
        check(s.get("F/B"), 4, 3, 4, (2 - 1.0) / 4);
        check(s.get("F/C"), 2, 2, 4, (4 - 0.5) / 4);
        check(s.get("G/A"), 2, 0, 4, (3 - 0.0) / 4);
    }

    @Test void headerAndOneBasedWeightColumnsAgreeWithExplicitSum() throws Exception {
        Files.writeString(weights, "CHR SNP BP EA OTHER WEIGHT\n1 rsB 20 T G -0.5\n1 rsA 10 A G 2\n");
        var s = scores(run(0, "--columns", "2,4,6", "--header", "true", "--mode", "sum"), "SCORESUM");
        check(s.get("F/A"), 4, 3, 4, 3.5);
        check(s.get("F/B"), 4, 3, 4, 1);
        check(s.get("F/C"), 2, 2, 4, 3.5);
        check(s.get("G/A"), 2, 0, 4, 3);
    }

    @Test void omissionShrinksOnlyTheUnobservedDenominator() throws Exception {
        var s = scores(run(0, "--missing", "omit"), "SCORE");
        check(s.get("F/A"), 4, 3, 4, 0.875);
        check(s.get("F/C"), 2, 2, 2, 2);
        check(s.get("G/A"), 2, 0, 2, 0);
    }

    @Test void centeringSubtractsFounderExpectationAndMissingTermsAreZero() throws Exception {
        var s = scores(run(0, "--center", "true"), "SCORE");
        // The uncentered expected sum = 2*1.5 - 0.5*1 = 2.5.
        check(s.get("F/A"), 4, 3, 4, 0.25);
        check(s.get("F/B"), 4, 3, 4, -0.375);
        check(s.get("F/C"), 2, 2, 4, 0.25);
        check(s.get("G/A"), 2, 0, 4, 0.125);
    }

    @Test void optionalNonfoundersChangeReferenceFrequencies() throws Exception {
        var s = scores(run(0, "--nonfounders", "true"), "SCORE");
        check(s.get("G/A"), 2, 0, 4, (2 * (5.0 / 3)) / 4);
        check(s.get("F/C"), 2, 2, 4, 0.875);
    }

    @Test void keepMatchesBothIdentifiersBeforeEstimatingFrequency() throws Exception {
        Path keep = Files.writeString(dir.resolve("keep"), "G A\nF B\n");
        var s = scores(run(0, "--keep", keep.toString()), "SCORE");
        assertEquals(2, s.size());
        // F/B is the only remaining founder with a call at rsA.
        check(s.get("G/A"), 2, 0, 4, 0.5);
        check(s.get("F/B"), 4, 3, 4, 0.25);
    }

    @Test void incompatibleAlleleAndAbsentMarkerDoNotEnterDenominator() throws Exception {
        Files.writeString(weights, MODEL + "rsC G 250\nabsent A 900\n");
        Path out = run(0);
        check(scores(out, "SCORE").get("G/A"), 2, 0, 4, 0.75);
        try (var variants = PhmTables.open(out.resolve("variants.tsv"), "status")) {
            var rows = variants.getRecords();
            assertEquals(4, rows.size());
            assertTrue(rows.stream().map(r -> r.get("status")).distinct().count() >= 2);
        }
        assertFalse(Files.readString(out.resolve("WARNINGS.md")).isBlank());
    }

    @Test void missingFileOrNoUsableWeightsSkipsInsteadOfReportingZero() throws Exception {
        Files.writeString(weights, "absent A 2\nrsC G 1\n");
        run(3);
        weights = dir.resolve("absent.txt");
        run(3);
    }

    @Test void invalidCoefficientsAndDuplicateMatchedWeightsFail() throws Exception {
        for (String invalid : List.of("broken", "NaN", "Infinity")) {
            Files.writeString(weights, "rsA A " + invalid + "\nrsB T 1\n");
            run(2);
        }
        Files.writeString(weights, MODEL + "rsA A 3\n");
        run(2);
    }

    @Test void ambiguousBimIdentifierAndMatchedSexChromosomeFail() throws Exception {
        Path bim = Path.of(prefix + ".bim");
        Files.writeString(bim, BIM.replace("rsC", "rsA"));
        run(2);
        Files.writeString(bim, BIM.replace("1 rsB", "X rsB"));
        run(2);
    }

    @Test void conflictingAndInvalidFlagsFail() throws Exception {
        run(2, "--mode", "sum", "--missing", "omit");
        run(2, "--center", "true", "--missing", "omit");
        run(2, "--mode", "standardize");
        run(2, "--columns", "0,2,3");
        run(2, "--header", "sometimes");
    }

    @Test void uncalledWithZeroWeightsPreservesUndefinedAverage() throws Exception {
        Files.writeString(Path.of(prefix + ".bim"), "\n" + BIM.replace("1 rsB", "\n1 rsB"));
        Files.writeString(weights, "rsB T 0\n");
        var s = scores(run(0, "--missing", "omit"), "SCORE");
        assertEquals("nan", s.get("F/C").get("SCORE"));
        assertEquals("NO_CALLS", s.get("F/C").get("status"));
        assertEquals("0", s.get("F/C").get("DENOM"));
        check(s.get("F/A"), 2, 1, 2, 0);
    }

    @Test void alleleOrderChangesReferenceLabelsButNotTheEffectAllele() throws Exception {
        Path a = run(0), b = run(0, "--keep-allele-order", "true");
        assertEquals(Files.readString(a.resolve("scores.tsv")), Files.readString(b.resolve("scores.tsv")));
        try (var first = PhmTables.open(a.resolve("variants.tsv"), "effective_A1");
             var kept = PhmTables.open(b.resolve("variants.tsv"), "effective_A1")) {
            assertEquals("G", first.getRecords().get(0).get("effective_A1"));
            assertEquals("A", kept.getRecords().get(0).get("effective_A1"));
        }
    }
}
