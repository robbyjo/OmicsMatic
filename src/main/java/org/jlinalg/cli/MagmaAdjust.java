/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.math.BigDecimal;
import java.nio.file.Path;
import java.util.*;

import org.jlinalg.genetics.MagmaTables;
import org.jlinalg.genetics.ScdrsScores;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Correct previously computed MAGMA results in user-declared hypothesis families. */
final class MagmaAdjust {
    private MagmaAdjust() {}
    private static final List<String> HEADER = List.of(
            "family", "trait", "kind", "results", "p_column", "method", "alpha", "n_tests");
    private static final Set<String> GENE_P = Set.of("P", "P_MULTI", "P_SNPWISE_MEAN", "P_SNPWISE_TOP1");

    private record Policy(String kind, String column, String method, double alpha, int n) {}
    private record Source(String trait, Path file) {}
    private record Test(String trait, String id, double p) {}
    private record Family(Policy policy, List<Source> sources) {}

    static int run(Map<String,String> options, PrintStream out, PrintStream err) {
        return VariantScoreAnalysis.execute("MAGMA", "adjust", options, out, err, (dir, meta, warnings) -> {
            if (!Set.of("method", "families", "comparison", "out").containsAll(options.keySet()))
                throw new IOException("Use only --families, --comparison and --out with --method adjust");
            String comparison = options.getOrDefault("comparison", "lt");
            if (!Set.of("lt", "le").contains(comparison)) throw new IOException("Choose --comparison lt or le");
            var manifest = input(options, "families");
            var families = readFamilies(manifest);
            meta.put("engine", "native-java-magma-adjust");
            meta.put("families_sha256", manifest.sha256());
            meta.put("comparison", comparison);
            meta.put("family_count", families.size());
            var files = new LinkedHashMap<Path,Pin>();
            try (var results = output(dir, "results.tsv", "family", "trait", "kind", "id", "p_column",
                         "p", "method", "n_tests", "alpha", "adjusted_p", "significant");
                 var summary = output(dir, "families.tsv", "family", "kind", "p_column", "method", "alpha",
                         "comparison", "traits", "n_tests", "supplied", "absent", "significant", "zero_p")) {
                for (var entry : families.entrySet()) {
                    var family = entry.getValue();
                    var tests = new ArrayList<Test>();
                    for (Source source : family.sources()) {
                        Path file = source.file();
                        if (!files.containsKey(file)) files.put(file, Pin.read(file));
                        readTests(source, family.policy(), tests);
                    }
                    adjust(entry.getKey(), family, tests, comparison, results, summary, warnings);
                }
            }
            var hashes = new LinkedHashMap<String,String>();
            for (var entry : files.entrySet()) {
                entry.getValue().check();
                hashes.put(entry.getKey().toString(), entry.getValue().sha256());
            }
            meta.put("result_files_sha256", hashes);
            manifest.check();
        });
    }

    private static Map<String,Family> readFamilies(Pin manifest) throws IOException {
        var families = new LinkedHashMap<String,Family>();
        try (var csv = open(manifest.path(), HEADER.toArray(String[]::new))) {
            if (!csv.getHeaderNames().equals(HEADER))
                throw new IOException("Expected the manifest columns " + HEADER + " in this order");
            for (var row : csv) {
                String name = field(row, "family"), trait = field(row, "trait");
                String kind = field(row, "kind"), col = field(row, "p_column");
                String method = field(row, "method");
                double alpha = probability(field(row, "alpha"));
                int n = positive(field(row, "n_tests"), "n_tests");
                if (!Set.of("gene", "set", "property", "self").contains(kind))
                    throw new IOException("Use kind gene, set, property or self in " + name);
                if (!(kind.equals("gene") ? GENE_P.contains(col) : col.equals("P")))
                    throw new IOException("Unsupported probability column " + col + " for " + kind);
                if (!Set.of("bh", "bonferroni", "fixed").contains(method) || alpha <= 0)
                    throw new IOException("Choose bh, bonferroni or fixed with 0 < alpha <= 1 for " + name);
                var policy = new Policy(kind, col, method, alpha, n);
                Family family = families.computeIfAbsent(name, k -> new Family(policy, new ArrayList<>()));
                if (!family.policy().equals(policy)) throw new IOException("Inconsistent family definition for " + name);
                Path file = manifest.path().resolveSibling(field(row, "results")).normalize();
                for (Source source : family.sources()) {
                    if (source.trait().equals(trait) || source.file().equals(file))
                        throw new IOException("Repeated trait or source in family " + name + ". Check " + trait);
                }
                family.sources().add(new Source(trait, file));
            }
        }
        if (families.isEmpty()) throw new IOException("Add at least one hypothesis family");
        return families;
    }

    private static double probability(String text) throws IOException {
        try {
            var decimal = new BigDecimal(text);
            double p = decimal.doubleValue();
            if (decimal.signum() >= 0 && decimal.compareTo(BigDecimal.ONE) <= 0
                    && (p != 0 || decimal.signum() == 0)) return p;
        } catch (NumberFormatException ignored) {}
        throw new IOException("Expected a numeric probability in [0,1] representable as a double, found " + text);
    }

    private static void readTests(Source source, Policy policy, List<Test> tests) throws IOException {
        var table = MagmaTables.table(source.file());
        String key = switch (policy.kind()) {
            case "gene" -> "GENE";
            case "self" -> "GENE_SET";
            default -> "VARIABLE";
        };
        if (!table.columns().containsAll(List.of(key, policy.column())))
            throw new IOException("Expected " + key + " and " + policy.column() + " in " + source.file());
        var seen = new HashSet<String>();
        for (var row : table.rows()) {
            String id = row.get(key);
            if (!seen.add(id)) throw new IOException("Repeated test " + id + " for " + source.trait()
                    + ". Separate model terms and supply unique target IDs");
            if (key.equals("VARIABLE")) {
                String expected = policy.kind().equals("set") ? "SET" : "COVAR";
                if (!expected.equals(row.get("TYPE")))
                    throw new IOException("Expected TYPE " + expected + " for " + id + " in " + source.file());
            }
            if (tests.size() == policy.n())
                throw new IOException("More tests than declared for " + source.trait() + ". Check n_tests and family membership");
            tests.add(new Test(source.trait(), id, probability(row.get(policy.column()))));
        }
    }

    private static void adjust(String name, Family family, List<Test> tests, String comparison,
                               VariantScoreAnalysis.TableWriter results, VariantScoreAnalysis.TableWriter summary,
                               List<String> warnings) throws IOException {
        Policy policy = family.policy();
        int missing = policy.n() - tests.size();
        if (missing > 0) {
            if (policy.method().equals("bh"))
                throw new IOException("Incomplete BH family " + name + ". Supply all " + policy.n()
                        + " raw tests, including nonsignificant rows");
            warnings.add("PARTIAL FAMILY " + name + ". Missing " + missing + " of " + policy.n()
                    + " declared tests. Check the denominator. Counts cover only the supplied rows.");
        }
        boolean fixed = policy.method().equals("fixed");
        double[] bh = policy.method().equals("bh")
                ? ScdrsScores.benjaminiHochberg(tests.stream().mapToDouble(Test::p).toArray()) : null;
        int selected = 0, zero = 0;
        for (int i = 0; i < tests.size(); i++) {
            Test test = tests.get(i);
            double p = test.p();
            if (p == 0) zero++;
            double score = fixed ? p : bh == null ? Math.min(1, p * policy.n()) : bh[i];
            boolean hit = comparison.equals("lt") ? score < policy.alpha() : score <= policy.alpha();
            if (hit) selected++;
            results.printRecord(name, test.trait(), policy.kind(), test.id(), policy.column(), p,
                    policy.method(), policy.n(), policy.alpha(), fixed ? "NA" : Double.toString(score), hit);
        }
        if (zero > 0) warnings.add("ZERO P in " + name + " for " + zero
                + " tests. Check rounding and underflow against the original output.");
        summary.printRecord(name, policy.kind(), policy.column(), policy.method(), policy.alpha(),
                comparison, family.sources().size(), policy.n(), tests.size(), missing, selected, zero);
    }
}
