/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class TwinAceCliTest {
    @TempDir Path tmp;
    private static final String ESTIMATES = "trait\tadjustment\tmodel\tmz\tdz\tcomplete_mz\tcomplete_dz\t"
            + "singletons\tomitted_pairs\tranked_observations\tA\tC\tE\th2\tc2\te2\tr_mz\tr_dz\tminus2ll\taic\tboundary";
    private static final String COEFFICIENTS = "trait\tadjustment\tmodel\tterm\testimate";
    private static final double EPS = 1e-6;

    private Path run(int status, String... options) throws IOException {
        Path dir = tmp.resolve(UUID.randomUUID().toString());
        var args = new ArrayList<>(List.of("openmx"));
        args.addAll(List.of(options));
        args.addAll(List.of("--out", dir.toString(), "--no-config", "--no-log"));
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log)) {
            assertEquals(status, JLinAlgCli.run(args.toArray(String[]::new), stream, stream), log::toString);
        }
        assertFalse(Files.exists(dir.resolve("work")));
        if (status != 0) {
            String marker = status == 3 ? "SKIP3" : "FAIL2";
            assertTrue(log.toString().contains(marker), log::toString);
            assertTrue(Files.readString(dir.resolve("WARNINGS.md")).contains(marker));
            assertFalse(Files.exists(dir.resolve("estimates.tsv")));
            assertFalse(Files.exists(dir.resolve("coefficients.tsv")));
        }
        return dir;
    }

    private static List<Map<String,String>> table(Path dir, String file, String header) throws IOException {
        var lines = Files.readAllLines(dir.resolve(file));
        assertEquals(header, lines.get(0));
        String[] columns = header.split("\t");
        var rows = new ArrayList<Map<String,String>>();
        for (String line : lines.subList(1, lines.size())) {
            String[] fields = line.split("\t", -1);
            assertEquals(columns.length, fields.length, line);
            var row = new LinkedHashMap<String,String>();
            for (int i = 0; i < columns.length; i++) row.put(columns[i], fields[i]);
            rows.add(row);
        }
        return rows;
    }

    private static double number(Map<String,String> row, String column) {
        return Double.parseDouble(row.get(column));
    }

    // Orthogonal signs produce 16 complete pairs per group with variance 4 and MZ/DZ covariances 3/2.
    private Path twins() throws IOException {
        var data = new StringBuilder("pair\ttwin\tzygosity\tx\tage\tBMI\tadipocyte\tmacrophage\tMVEC\tconstant\n");
        for (String z : List.of("MZ", "DZ")) {
            int cov = z.equals("MZ") ? 3 : 2;
            for (int i = 0; i < 16; i++) {
                int s = (i & 1) == 0 ? 1 : -1, d = (i & 2) == 0 ? 1 : -1;
                int u = (i & 4) == 0 ? 1 : -1, v = (i & 8) == 0 ? 1 : -1;
                int age = 40 + 5 * u;
                for (int t = 1; t <= 2; t++) {
                    double x = 10 + .5 * age + s * Math.sqrt((4 + cov) / 2.0)
                            + (t == 1 ? d : -d) * Math.sqrt((4 - cov) / 2.0);
                    data.append(z).append(i).append('\t').append(t).append('\t').append(z).append('\t')
                            .append(x).append('\t').append(age).append('\t').append(25 + 2 * v).append('\t')
                            .append(.55 + .03 * u * v).append('\t').append(.15 + .01 * u * s).append('\t')
                            .append(.10 + .01 * v * s).append("\t1\n");
                }
            }
        }
        data.append("s1\t1\tMZ\t32\t40\t25\t.55\t.15\t.10\t1\n")
                .append("s2\t2\tDZ\t28\t40\t25\t.55\t.15\t.10\t1\n");
        return Files.writeString(tmp.resolve("twins.tsv"), data);
    }

    @Test void nativeEstimatesRecoverTheAgeEffectAndNestedModels() throws IOException {
        Path dir = run(0, "ace", "--input", twins().toString(), "--traits", "x", "--covariates", "age",
                "--models", "ACE,AE,CE,E", "--transform", "raw", "--missing", "complete", "--engine", "java");
        var models = new HashMap<String,Map<String,String>>();
        for (var row : table(dir, "estimates.tsv", ESTIMATES)) {
            assertEquals("x", row.get("trait"));
            assertNull(models.put(row.get("model"), row));
            for (String key : List.of("mz", "dz", "complete_mz", "complete_dz")) assertEquals("16", row.get(key));
            assertEquals("0", row.get("singletons"));
            assertEquals("2", row.get("omitted_pairs"));
            assertEquals("0", row.get("ranked_observations"));
            assertEquals(1, number(row, "h2") + number(row, "c2") + number(row, "e2"), EPS);
            assertTrue(Double.isFinite(number(row, "aic")));
        }
        assertEquals(Set.of("ACE", "AE", "CE", "E"), models.keySet());
        var ace = models.get("ACE");
        assertEquals(2, number(ace, "A"), EPS);
        assertEquals(1, number(ace, "C"), EPS);
        assertEquals(1, number(ace, "E"), EPS);
        assertEquals(.5, number(ace, "h2"), EPS);
        assertEquals(.75, number(ace, "r_mz"), EPS);
        assertEquals(.5, number(ace, "r_dz"), EPS);
        assertEquals(64 * (Math.log(2 * Math.PI) + 1) + 16 * Math.log(7 * 12), number(ace, "minus2ll"), EPS);
        for (String reduced : List.of("AE", "CE", "E"))
            assertTrue(number(models.get(reduced), "minus2ll") > number(ace, "minus2ll"));
        assertEquals(0, number(models.get("AE"), "C"), EPS);
        assertEquals(0, number(models.get("CE"), "A"), EPS);
        assertEquals(4, number(models.get("E"), "E"), EPS);
        var beta = table(dir, "coefficients.tsv", COEFFICIENTS);
        assertEquals(8, beta.size());
        for (int i = 0; i < beta.size(); i += 2) {
            assertEquals(beta.get(i).get("model"), beta.get(i + 1).get("model"));
            assertEquals(10, number(beta.get(i), "estimate"), EPS);
            assertEquals("age", beta.get(i + 1).get("term"));
            assertEquals(.5, number(beta.get(i + 1), "estimate"), EPS);
        }
    }

    @Test void rankTransformIncludesSingletonsForBothOriginalAndDerivedTraits() throws IOException {
        Path specs = Files.writeString(tmp.resolve("derived.tsv"), "trait\toperation\tinputs\nsum\tsum\tx,constant\n");
        Path dir = run(0, "ace", "--input", twins().toString(), "--traits", "x,sum", "--derived", specs.toString(),
                "--covariates", "age", "--transform", "rank", "--offset", "0.375", "--missing", "fiml", "--models", "ACE");
        var rows = table(dir, "estimates.tsv", ESTIMATES);
        assertEquals(2, rows.size());
        assertEquals(Set.of("x", "sum"), Set.of(rows.get(0).get("trait"), rows.get(1).get("trait")));
        for (var row : rows) {
            assertEquals("16", row.get("complete_mz"));
            assertEquals("16", row.get("complete_dz"));
            assertEquals("2", row.get("singletons"));
            assertEquals("0", row.get("omitted_pairs"));
            assertEquals("66", row.get("ranked_observations"));
        }
        assertEquals(number(rows.get(0), "minus2ll"), number(rows.get(1), "minus2ll"), EPS);
    }

    @Test void studyPresetsHaveDistinctCovariatesAndUseCompletePairsAfterRanking() throws IOException {
        String input = twins().toString();
        for (String tissue : List.of("adipose", "serum")) {
            Path dir = run(0, "r049", "--tissue", tissue, "--input", input, "--traits", "x");
            var rows = table(dir, "estimates.tsv", ESTIMATES);
            assertEquals(tissue.equals("adipose") ? 4 : 1, rows.size());
            var terms = new HashMap<String,Set<String>>();
            for (var row : rows) {
                assertEquals("ACE", row.get("model"));
                assertEquals("0", row.get("singletons"));
                assertEquals("2", row.get("omitted_pairs"));
                assertEquals("66", row.get("ranked_observations"));
                assertNull(terms.put(row.get("adjustment"), new HashSet<>()));
            }
            for (var row : table(dir, "coefficients.tsv", COEFFICIENTS)) {
                var selected = terms.get(row.get("adjustment"));
                assertNotNull(selected);
                assertTrue(selected.add(row.get("term")));
            }
            var expected = new HashSet<Set<String>>();
            expected.add(Set.of("age"));
            if (tissue.equals("adipose")) {
                expected.add(Set.of("age", "BMI"));
                expected.add(Set.of("age", "adipocyte", "macrophage", "MVEC"));
                expected.add(Set.of("age", "BMI", "adipocyte", "macrophage", "MVEC"));
            }
            for (var selected : terms.values()) {
                assertTrue(selected.removeIf(term -> term.equalsIgnoreCase("intercept") || term.equals("(Intercept)")));
            }
            assertEquals(expected, new HashSet<>(terms.values()));
        }
    }

    @Test void missingInputsAndMissingRscriptAreActionableSkips() throws IOException {
        run(3, "ace", "--input", tmp.resolve("absent.tsv").toString(), "--traits", "x");
        Path skipped = run(3, "ace", "--input", twins().toString(), "--traits", "x", "--engine", "openmx",
                "--rscript", tmp.resolve("absent Rscript").toString(), "--timeout", "10");
        assertTrue(Files.readString(skipped.resolve("WARNINGS.md")).contains("Rscript"));
    }

    @Test void malformedOrUnidentifiableInputsPublishNoPartialTables() throws IOException {
        Path data = twins();
        String input = data.toString();
        run(2, "ace", "--input", input, "--traits", "x,constant", "--models", "E");
        run(2, "ace", "--input", input, "--traits", "x", "--covariates", "absent");
        run(2, "ace", "--input", input, "--traits", "x", "--models", "ADE");
        run(2, "r049", "--input", input, "--traits", "x", "--tissue", "liver");
        Files.writeString(data, "s1\t1\tMZ\t32\t40\t25\t.55\t.15\t.10\t1\n", StandardOpenOption.APPEND);
        run(2, "ace", "--input", input, "--traits", "x");
    }
}
