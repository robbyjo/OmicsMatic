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
import java.util.List;
import java.util.Map;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;

class LdscExpressionTest {
    private static final String RG = "trait1\ttrait2\trg\n";
    private static final String GENETIC = RG + "C\tB\t.7\nA\tB\t.1\nC\tA\t.4\n";
    private static final String LONG = "assay\ttrait1\ttrait2\trho\n";
    private static final String MANIFEST = "assay\tfile\nbrain\tdata/raw.tsv\n";
    private static final String RAW = "id\tC\tB\tD\tA\nC\t1\t.8\t.3\t-.1\nB\t.8\t1\t.4\t-.4\n"
            + "D\t.3\t.4\t1\t.9\nA\t-.1\t-.4\t.9\t1\n";

    @TempDir Path dir;

    private static String assay(String name, double ab, double ac, double bc) {
        return name + "\tA\tC\t" + ac + "\n" + name + "\tB\tC\t" + bc + "\n" + name + "\tB\tA\t" + ab + "\n";
    }

    private Path run(int code, String traits, String genetic, String option, String input, String... extra)
            throws IOException {
        Path g = dir.resolve("correlations.tsv");
        Path x = dir.resolve("input.tsv");
        Path out = dir.resolve("new");
        if (genetic != null) Files.writeString(g, genetic);
        if (input != null) Files.writeString(x, input);
        var args = new ArrayList<>(List.of("rg-expression", "--traits", traits, "--correlations", g.toString(),
                option, x.toString(), "--out", out.toString()));
        args.addAll(List.of(extra));
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log, true, StandardCharsets.UTF_8)) {
            int actual = LdscToolsCli.run(args.toArray(String[]::new), stream, stream);
            assertEquals(code, actual, log.toString(StandardCharsets.UTF_8));
        }
        String warnings = Files.readString(out.resolve("WARNINGS.md"));
        assertTrue(Files.isRegularFile(out.resolve("analysis-status.json")));
        if (code != 0) {
            assertTrue(warnings.contains(code == 3 ? "SKIP3" : "FAIL2"), warnings);
            assertFalse(Files.exists(out.resolve("concordance.tsv")));
        }
        return out;
    }

    private static List<Map<String,String>> rows(Path out) throws IOException {
        try (var parser = AnalysisFileSupport.open(out.resolve("concordance.tsv"),
                "scope", "assay", "pairs_expected", "pairs_used", "spearman_rho", "status")) {
            return parser.getRecords().stream().map(r -> r.toMap()).toList();
        }
    }

    private static void check(List<Map<String,String>> rows, String scope, String assay, int pairs, Double expected) {
        var match = rows.stream().filter(r -> scope.equals(r.get("scope")) && assay.equals(r.get("assay"))).toList();
        assertEquals(1, match.size(), rows::toString);
        var row = match.get(0);
        assertEquals(Integer.toString(pairs), row.get("pairs_expected"));
        if (expected == null) {
            assertEquals("NO_RESULT", row.get("status"));
            assertEquals("NA", row.get("spearman_rho"));
        } else {
            assertEquals("OK", row.get("status"));
            assertEquals(Integer.toString(pairs), row.get("pairs_used"));
            assertEquals(expected, Double.parseDouble(row.get("spearman_rho")), 1e-12);
        }
    }

    @Test void joinsUnorderedPairsByNameAndAggregatesBeforeRanking() throws IOException {
        String g = "trait1\ttrait2\trg\tse\nC\tB\t.7\t.2\nA\tB\t.1\t.1\nC\tA\t.4\t.3\n";
        String x = LONG + assay("outlier", .9, .6, -.9) + "outlier\tD\tA\t.2\n"
                + assay("first", .1, .2, .3) + assay("second", .1, .2, .3);
        var r = rows(run(0, "B,C,A", g, "--expression", x));
        assertEquals(5, r.size());
        check(r, "median", "NA", 3, 1.0);
        check(r, "mean", "NA", 3, -1.0);
        check(r, "assay", "outlier", 3, -1.0);
        check(r, "assay", "first", 3, 1.0);
        check(r, "assay", "second", 3, 1.0);
    }

    @Test void evenAssayCountUsesBothMiddleValues() throws IOException {
        String x = LONG + assay("high", 1, 1, .7) + assay("upper", .6, .9, .4)
                + assay("low", -.8, -.7, -1) + assay("lower", -.5, -.6, .12);
        var r = rows(run(0, "A,B,C", GENETIC, "--expression", x));
        // The medians are .05, .15, .26. Neither middle order statistic alone gives this order.
        check(r, "median", "NA", 3, 1.0);
        check(r, "mean", "NA", 3, -.5);
    }

    @Test void usesMidranksForTiesInBothVectors() throws IOException {
        String g = RG + "A\tB\t-.2\nA\tC\t-.2\nC\tB\t.1\n";
        var r = rows(run(0, "A,B,C", g, "--expression", LONG + assay("ties", 0, .8, .8)));
        // Centered ranks (-.5, -.5, 1) and (-1, .5, .5) have correlation 1/2.
        check(r, "assay", "ties", 3, .5);
        check(r, "median", "NA", 3, .5);
    }

    @Test void figure5fOrdinalRegressionOnFifteenDiseasePairs() throws IOException {
        // Lee et al., doi.org/10.1038/s41586-025-09573-z, Fig. 5f. Ascending marker ranks
        // are scaled into [0,1] for this test. They are not measured correlations.
        String[] pairs = {"AD DLBD", "AD PD", "AD BD", "DLBD BD", "FTD BD", "PD BD", "DLBD PD",
                "AD FTD", "DLBD FTD", "PD FTD", "AD SCZ", "SCZ BD", "DLBD SCZ", "FTD SCZ", "PD SCZ"};
        int[] genetic = {13,9,4,1,6,5,14,10,11,12,7,15,2,8,3};
        int[] expression = {15,14,4,2,1,5,13,10,12,6,11,9,8,3,7};
        var g = new StringBuilder(RG);
        var x = new StringBuilder(LONG);
        for (int i = 0; i < pairs.length; i++) {
            String pair = pairs[i].replace(' ', '\t');
            g.append(pair).append('\t').append(genetic[i] / 16.0).append('\n');
            x.append("plotted\t").append(pair).append('\t').append(expression[i] / 16.0).append('\n');
        }
        var r = rows(run(0, "AD,DLBD,PD,FTD,SCZ,BD", g.toString(), "--expression", x.toString()));
        check(r, "assay", "plotted", 15, 0.6035714285714286);
    }

    @ParameterizedTest
    @ValueSource(strings = {"", "partial\tA\tC\tNA\n"})
    void missingPairDoesNotShortenTheComparisonOrEraseOtherAssays(String third) throws IOException {
        String x = LONG + assay("complete", -.3, 0, .9) + "partial\tB\tC\t.7\npartial\tA\tB\t.1\n" + third;
        var r = rows(run(0, "A,B,C", GENETIC, "--expression", x));
        check(r, "assay", "complete", 3, 1.0);
        check(r, "assay", "partial", 3, null);
        check(r, "median", "NA", 3, null);
        check(r, "mean", "NA", 3, null);
    }

    @Test void availableUsesOnlyObservedAssaysForEachPairWithoutChangingAssayResults() throws IOException {
        String x = LONG + assay("complete", -.3, -.2, .9)
                + "partial\tB\tC\t.7\npartial\tA\tB\t.05\npartial\tA\tC\tNA\n";
        var r = rows(run(0, "A,B,C", GENETIC, "--expression", x, "--missing", "available"));
        // Using -.2 for AC puts it below AB (-.125). Zero imputation would reverse that order.
        check(r, "assay", "complete", 3, 1.0);
        check(r, "assay", "partial", 3, null);
        check(r, "median", "NA", 3, .5);
        check(r, "mean", "NA", 3, .5);
    }

    @Test void constantAssayIsUndefinedEvenWhenOtherAssaysVary() throws IOException {
        var r = rows(run(0, "A,B,C", GENETIC, "--expression",
                LONG + assay("flat", .4, .4, .4) + assay("varying", -.2, .3, .6)));
        check(r, "assay", "flat", 3, null);
        check(r, "assay", "varying", 3, 1.0);
        check(r, "mean", "NA", 3, 1.0);
    }

    @Test void constantGeneticVectorGivesNoResult() throws IOException {
        String g = RG + "A\tB\t0\nA\tC\t0\nC\tB\t0\n";
        var r = rows(run(0, "A,B,C", g, "--expression", LONG + assay("test", -.2, .3, .6)));
        check(r, "assay", "test", 3, null);
        check(r, "mean", "NA", 3, null);
        check(r, "median", "NA", 3, null);
    }

    @Test void resolvesRelativeMatricesAndUsesRequestedLabelsInAnyOrder() throws IOException {
        Files.writeString(Files.createDirectory(dir.resolve("data")).resolve("raw.tsv"), RAW);
        var r = rows(run(0, "A,B,C", GENETIC, "--matrices", MANIFEST));
        check(r, "assay", "brain", 3, 1.0);
        check(r, "median", "NA", 3, 1.0);
    }

    @Test void preservesUndefinedMatrixCells() throws IOException {
        Files.writeString(Files.createDirectory(dir.resolve("data")).resolve("raw.tsv"), RAW.replace("-.1", "NA"));
        var r = rows(run(0, "A,B,C", GENETIC, "--matrices", MANIFEST));
        check(r, "assay", "brain", 3, null);
        check(r, "mean", "NA", 3, null);
    }

    @ParameterizedTest
    @ValueSource(strings = {
            "id\tB\tA\nB\t1\t.2\nA\t.2\t1\n",
            "id\tA\tB\tC\nA\t1\t.2\t.3\nB\t.1\t1\t.4\nC\t.3\t.4\t1\n",
            "id\tA\tB\tC\nA\t1\t.2\t.3\nA\t.2\t1\t.4\nC\t.3\t.4\t1\n"
    })
    void rejectsMissingTraitsAsymmetryAndRepeatedRows(String matrix) throws IOException {
        Files.writeString(Files.createDirectory(dir.resolve("data")).resolve("raw.tsv"), matrix);
        run(2, "A,B,C", GENETIC, "--matrices", MANIFEST);
    }

    @ParameterizedTest
    @ValueSource(strings = {"B\tA\t.1\n", "A\tB\t.1\n", "A\tA\t.1\n"})
    void rejectsDuplicateAndSelfGeneticPairs(String extra) throws IOException {
        run(2, "A,B,C", GENETIC + extra, "--expression", LONG + assay("a", .1, .2, .3));
    }

    @Test void rejectsIncompleteGeneticPanel() throws IOException {
        run(2, "A,B,C", RG + "A\tB\t.1\nA\tC\t.4\n", "--expression", LONG + assay("a", .1, .2, .3));
    }

    @ParameterizedTest
    @ValueSource(strings = {"NA", "NaN", "Infinity", "bad"})
    void rejectsNonNumericOrUnavailableGeneticCorrelations(String value) throws IOException {
        run(2, "A,B,C", GENETIC.replace(".7", value), "--expression", LONG + assay("a", .1, .2, .3));
    }

    @ParameterizedTest
    @ValueSource(strings = {"a\tA\tB\t.1\n", "a\tB\tA\t.1\n", "a\tC\tC\t1\n", "a\tA\tC\n"})
    void rejectsDuplicateSelfAndRaggedExpressionRows(String extra) throws IOException {
        run(2, "A,B,C", GENETIC, "--expression", LONG + assay("a", .1, .2, .3) + extra);
    }

    @ParameterizedTest
    @ValueSource(strings = {"1.001", "-1.01", "bad", "Infinity"})
    void rejectsInvalidExpressionCorrelations(String value) throws IOException {
        String x = LONG + assay("a", .1, .2, .3).replace("0.2", value);
        run(2, "A,B,C", GENETIC, "--expression", x);
    }

    @Test void rejectsRepeatedRequestedTraits() throws IOException {
        run(2, "A,B,C,A", GENETIC, "--expression", LONG + assay("a", .1, .2, .3));
    }

    @Test void missingGeneticTableSkips() throws IOException {
        run(3, "A,B,C", null, "--expression", LONG + assay("a", .1, .2, .3));
    }

    @Test void missingExpressionTableSkips() throws IOException {
        run(3, "A,B,C", GENETIC, "--expression", null);
    }

    @Test void missingMatrixListedInManifestSkips() throws IOException {
        run(3, "A,B,C", GENETIC, "--matrices", MANIFEST);
    }

    @Test void permitsPartialAssayOnlyWhenRequestedAndKeepsAllPairDenominators() throws IOException {
        String g = GENETIC + "A\tD\t.8\nB\tD\t.6\nD\tC\t.3\n";
        String x = LONG + assay("only", 0, .1, .2);
        Path out = run(0, "A,B,C,D", g, "--expression", x, "--assay-pairs", "available");
        var results = rows(out);
        check(results, "mean", "NA", 6, null);
        check(results, "median", "NA", 6, null);
        var subset = results.stream().filter(r -> r.get("scope").equals("assay")).findFirst().orElseThrow();
        assertEquals("3", subset.get("pairs_used"));
        assertEquals("6", subset.get("pairs_expected"));
        assertEquals(1, Double.parseDouble(subset.get("spearman_rho")), 1e-12);
        assertEquals(7, Files.readAllLines(out.resolve("observations.tsv")).size());
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("denominators"));
    }

    @Test void availableStillRequiresThreePairs() throws IOException {
        var r = rows(run(0,"A,B,C",GENETIC,"--expression", LONG + "a\tA\tB\t.1\na\tA\tC\t.2\n",
                "--assay-pairs","available","--missing","available"));
        check(r, "assay", "a", 3, null);
        check(r, "mean", "NA", 3, null);
        assertTrue(Files.readString(dir.resolve("new/analysis-status.json")).contains("NO_RESULT"));
    }

    @Test void rejectsDisplayMatrix() throws IOException {
        Files.writeString(Files.createDirectory(dir.resolve("data")).resolve("matrix.tsv"), RAW);
        run(2,"A,B,C",GENETIC,"--matrices", MANIFEST.replace("raw.tsv","matrix.tsv"));
    }

    @Test void rejectsNonadmittedFits() throws IOException {
        String g = "trait1\ttrait2\trg\tstatus\nC\tB\t.7\tOK\nA\tB\t.1\tfailed\nC\tA\t.4\tOK\n";
        run(2,"A,B,C",g,"--expression",LONG + assay("x",.3,.4,.5));
    }

    @Test void preservesRgBeyondUnitIntervalWithWarning() throws IOException {
        Path out = run(0,"A,B,C",GENETIC.replace(".7","1.1"),"--expression",LONG+assay("x",0,.1,.2));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("without clipping"));
        assertTrue(Files.readString(out.resolve("pairs.tsv")).contains("1.1"));
    }

    @Test void refusesImplicitDeletionPolicy() throws IOException {
        run(2,"A,B,C",GENETIC,"--expression",LONG + assay("x",0,.1,.2),"--missing","drop");
    }

    @Test void rejectsPaddedTraitNames() throws IOException {
        run(2,"A,B,C",GENETIC,"--expression",LONG+assay("x",0,.1,.2).replace("\tA\t","\t A\t"));
    }

    @Test void rejectsTwoSources() throws IOException {
        run(2,"A,B,C",GENETIC,"--expression",LONG + assay("x",0,.1,.2),"--matrices","x.tsv");
    }
}
