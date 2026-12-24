/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import org.apache.commons.csv.CSVRecord;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static java.nio.charset.StandardCharsets.UTF_8;
import static org.junit.jupiter.api.Assertions.*;

final class GwamaNativeTest {
    @TempDir Path temp;
    private static final String BASE = "trait marker cohort ea nea ";
    private static final String BETA = BASE + "beta se\n";
    private static final String P074 = BASE + "beta se ldsc_intercept maf lead_q\n";
    private static final String PAIR = "height rs1 A A C 0 1\nheight rs1 B C A -5 2\n";

    private Path run(int expected, String data, String scale, String model, String... options) throws IOException {
        Path root = Files.createTempDirectory(temp, "case-");
        Path input = root.resolve("input.tsv"), out = root.resolve("fit");
        if (data != null) Files.writeString(input, data.replace(' ', '\t'));
        var args = new ArrayList<>(List.of("--input", input.toString(), "--scale", scale, "--model", model,
                "--out", out.toString()));
        args.addAll(List.of(options));
        var log = new ByteArrayOutputStream();
        try (var console = new PrintStream(log, true, UTF_8)) {
            assertEquals(expected, GwamaNative.run(args.toArray(String[]::new), console, console), log::toString);
        }
        if (expected != 0) {
            assertTrue(log.toString(UTF_8).contains(expected == 3 ? "SKIP3" : "FAIL2"), log::toString);
            for (String file : List.of("results.tsv", "contributions.tsv", "decisions.tsv"))
                assertFalse(Files.exists(out.resolve(file)), file);
        }
        return out;
    }

    private static List<CSVRecord> rows(Path dir, String file) throws IOException {
        try (var table = PhmTables.open(dir.resolve(file))) {
            return table.getRecords();
        }
    }

    private static CSVRecord result(List<CSVRecord> fits, String marker, String model) {
        var found = fits.stream().filter(r -> r.get("marker").equals(marker) && r.get("model").equals(model)).toList();
        assertEquals(1, found.size(), marker + " " + model);
        return found.get(0);
    }

    private static void number(CSVRecord row, String field, double expected) {
        assertEquals(expected, Double.parseDouble(row.get(field)), 1e-11, field);
    }

    @Test void bothModelsUseAlignedEffectsAndFixedFitHeterogeneity() throws IOException {
        Path out = run(0, BETA + PAIR, "beta", "both");
        var members = rows(out, "contributions.tsv");
        assertEquals(2, members.size());
        assertEquals("false", members.get(0).get("swapped"));
        assertEquals("true", members.get(1).get("swapped"));
        number(members.get(1), "aligned_beta", 5);
        var fits = rows(out, "results.tsv");
        assertEquals(2, fits.size());
        for (var row : fits) {
            assertEquals("A", row.get("ea"));
            assertEquals("C", row.get("nea"));
            number(row, "studies", 2);
            number(row, "q", 5);
            number(row, "q_p", .0253473186774683);
            number(row, "i2", .8);
        }
        // Weights 1 and 1/4 give Q=5. The DL denominator is 2/5, so tau²=10.
        var fixed = result(fits, "rs1", "fixed");
        number(fixed, "beta", 1);
        number(fixed, "se", 2 / Math.sqrt(5));
        number(fixed, "tau2", 0);
        number(fixed, "z", Math.sqrt(5) / 2);
        number(fixed, "p", .2635333688817837); // GWAMA's historical polynomial tail.
        var random = result(fits, "rs1", "random");
        number(random, "tau2", 10);
        number(random, "beta", 2.2);
        number(random, "se", Math.sqrt(154) / 5);
        number(random, "z", 11 / Math.sqrt(154));
        number(random, "p", .37539540012587963);
    }

    @Test void outputControlChangesOnlyTheAssociationProbabilityAndItsLog() throws IOException {
        var raw = rows(run(0, BETA + PAIR, "beta", "fixed"), "results.tsv").get(0);
        var adjusted = rows(run(0, BETA + PAIR, "beta", "fixed", "--output-lambda", "4"), "results.tsv").get(0);
        for (String key : List.of("beta", "se", "lower95_beta", "upper95_beta", "z", "q", "q_p", "i2", "tau2"))
            assertEquals(raw.get(key), adjusted.get(key), key);
        number(adjusted, "p", .5761728004312275);
        number(adjusted, "neg_log10_p", -Math.log10(.5761728004312275));
    }

    @Test void oddsRatiosUseLowerLimitBeforeSwappingAndAgreeWithLogOdds() throws IOException {
        String odds = BASE + "or lower95\nrisk rs A A G 2 1\nrisk rs B G A .5 .25\n";
        double beta = Math.log(2), se = beta / 1.96;
        String log = BETA + "risk rs A A G " + beta + " " + se + "\nrisk rs B G A " + (-beta) + " " + se + "\n";
        for (Path out : List.of(run(0, odds, "or", "random"), run(0, log, "log-or", "random"))) {
            var fits = rows(out, "results.tsv");
            assertEquals(1, fits.size());
            var row = result(fits, "rs", "random");
            number(row, "beta", beta);
            number(row, "se", se / Math.sqrt(2));
            number(row, "tau2", 0);
            number(row, "or", 2);
            double lower = Math.exp(beta - beta / Math.sqrt(2));
            number(row, "lower95_or", lower);
            number(row, "upper95_or", Math.exp(beta + beta / Math.sqrt(2)));
            number(row, "or_se", (2 - lower) / 1.96);
        }
    }

    @Test void separatesStrataAndInflatesOnlyInterceptsAboveOne() throws IOException {
        String data = BASE + "beta se stratum ldsc_intercept\n"
                + "height rs1 A A C 1 .5 EUR 4\nheight rs1 B C A -3 1 EUR .81\n"
                + "height rs1 A A C -1 .5 EAS 4\nheight rs1 B C A 3 1 EAS .81\n";
        Path out = run(0, data, "beta", "fixed", "--ldsc", "true");
        var members = rows(out, "contributions.tsv");
        assertEquals(4, members.size());
        for (var row : members) number(row, "adjusted_se", 1);
        var fits = rows(out, "results.tsv");
        assertEquals(List.of("EUR", "EAS"), fits.stream().map(r -> r.get("stratum")).toList());
        number(fits.get(0), "beta", 2);
        number(fits.get(1), "beta", -2);
    }

    private static String group(String marker, int count, String maf, String leadQ) {
        var rows = new StringBuilder();
        for (int i = 1; i <= count; i++) {
            String effect = i == 1 ? "1 .5 4" : "3 1 .81";
            rows.append("height ").append(marker).append(" C").append(i).append(" A C ")
                    .append(effect).append(' ').append(maf).append(' ').append(leadQ).append('\n');
        }
        return rows.toString();
    }

    @Test void p074UsesExactMafStudyCountAndSuppliedLeadQBoundaries() throws IOException {
        double cutoff = .05 / 261;
        String data = P074 + group("solo", 1, ".001", "0")
                + group("boundary", 2, ".001", Double.toString(cutoff))
                + group("sparse", 3, ".000999", "0")
                + group("rare", 4, ".000999", Double.toString(Math.nextDown(cutoff)))
                + group("ordinary", 2, ".2", "NA");
        Path out = run(0, data, "beta", "p074");
        var decisions = rows(out, "decisions.tsv");
        assertEquals(List.of("solo", "boundary", "sparse", "rare", "ordinary"),
                decisions.stream().map(r -> r.get("marker")).toList());
        assertEquals(List.of("false", "true", "false", "true", "true"),
                decisions.stream().map(r -> r.get("retained")).toList());
        assertEquals(List.of("false", "false", "false", "true", "false"),
                decisions.stream().map(r -> r.get("sensitivity")).toList());
        var fits = rows(out, "results.tsv");
        assertEquals(4, fits.size());
        number(result(fits, "boundary", "fixed"), "beta", 2);
        number(result(fits, "rare", "fixed"), "studies", 4);
        number(result(fits, "rare", "random"), "studies", 4);
        number(result(fits, "ordinary", "fixed"), "studies", 2);
    }

    @Test void p074RejectsMissingOrInconsistentGroupInputs() throws IOException {
        run(2, BETA + PAIR, "beta", "p074");
        String first = P074 + "height rs A A C 1 1 1 .01 NA\n";
        for (String last : List.of(".02 NA", ".01 .001"))
            run(2, first + "height rs B A C 3 1 1 " + last + "\n", "beta", "p074");
        for (String bad : List.of("-1", "1.1"))
            run(2, P074 + group("invalid", 2, ".2", bad), "beta", "p074");
        run(2, P074 + group("invalid", 2, ".6", "NA"), "beta", "p074");
    }

    @Test void invalidLaterRecordsCannotPublishEarlierGroups() throws IOException {
        String prior = BETA + PAIR + "height rs2 A A C 1 1\n";
        for (String row : List.of("height rs1 C A C 1 1", "height rs2 A A C 1 1", "height rs2 B A A 1 1",
                "height rs2 B T G 1 1", "height rs2 B A C 1 0", "height rs2 B A C NaN 1"))
            run(2, prior + row + "\n", "beta", "both");
        run(2, BETA.replace("se", "SE") + PAIR, "beta", "fixed");
        run(2, BETA + PAIR, "beta", "fixed", "--ldsc", "true");
        run(2, BASE + "or lower95\nrisk rs A A C 2 2\n", "or", "fixed");
    }

    @Test void missingInputSkipsWithAnActionableWarning() throws IOException {
        Path out = run(3, null, "beta", "fixed");
        String warning = Files.readString(out.resolve("WARNINGS.md"));
        assertTrue(warning.contains("SKIP3") && warning.contains("input.tsv"), warning);
    }
}
