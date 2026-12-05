/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.math.BigDecimal;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Comparator;
import java.util.HashMap;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;

/** Count significant local correlations per locus using the specified study-wide test count. */
final class LavaHotspotsCli {
    private LavaHotspotsCli() { }

    private static final String HELP = """
            Usage: lava hotspots --bivar TABLE.tsv[.gz] --tests N [--alpha 0.05]
            Required columns: locus, phen1, phen2, rho, p (tab-separated).
            Supply the total number of bivariate tests performed after univariate screening.
            Counts hits when p * N < alpha. Loci with equal hit counts share a rank.
            R missing values (NA or NaN) and empty p or rho cells are reported on stderr.
            """;

    private record Pair(String first, String second) {
        static Pair unordered(String a, String b) {
            return a.compareTo(b) <= 0 ? new Pair(a, b) : new Pair(b, a);
        }
    }

    private static final class Locus {
        final String id;
        final Set<Pair> pairs = new HashSet<>();
        int measured, hits, positive, negative, zero, missingDirection;
        BigDecimal minP;

        Locus(String id) { this.id = id; }

        void add(String first, String second, BigDecimal p, BigDecimal rho, BigDecimal tests, BigDecimal alpha) {
            if (!pairs.add(Pair.unordered(first, second)))
                throw new IllegalArgumentException("Duplicate trait pair for locus " + id + " (" + first + ", " + second + ")");
            if (p == null) return;
            if (p.signum() < 0 || p.compareTo(BigDecimal.ONE) > 0)
                throw new IllegalArgumentException("p must be in [0, 1]");
            measured++;
            if (minP == null || p.compareTo(minP) < 0) minP = p;
            if (p.multiply(tests).compareTo(alpha) >= 0) return;
            hits++;
            if (rho == null) missingDirection++;
            else if (rho.signum() > 0) positive++;
            else if (rho.signum() < 0) negative++;
            else zero++;
        }
    }

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            Map<String, String> opts = new HashMap<>();
            for (int i = 0; i < args.length; i += 2) {
                if (i + 1 >= args.length || !Set.of("--bivar", "--tests", "--alpha").contains(args[i])
                        || opts.putIfAbsent(args[i], args[i + 1]) != null)
                    throw new IllegalArgumentException("Use one value per option. See lava hotspots --help.");
            }
            if (!opts.containsKey("--bivar") || !opts.containsKey("--tests"))
                throw new IllegalArgumentException("Supply --bivar and the study-wide --tests denominator.");
            long count = Long.parseLong(opts.get("--tests"));
            BigDecimal alpha = new BigDecimal(opts.getOrDefault("--alpha", "0.05"));
            if (count < 1 || alpha.signum() <= 0 || alpha.compareTo(BigDecimal.ONE) > 0)
                throw new IllegalArgumentException("Use a positive number of tests and alpha in (0, 1].");
            List<Locus> loci = read(Path.of(opts.get("--bivar")), BigDecimal.valueOf(count), alpha);
            long rows = loci.stream().mapToLong(v -> v.pairs.size()).sum();
            long measured = loci.stream().mapToLong(v -> v.measured).sum();
            long missingDirection = loci.stream().mapToLong(v -> v.missingDirection).sum();
            if (rows > count) throw new IllegalArgumentException("The table has more distinct tests than --tests. Check the denominator.");
            if (rows < count) err.printf("WARNING. Supplied %d of %d tests. Ranks and hit counts cover the supplied table.%n", rows, count);
            if (rows > measured) err.printf("WARNING. %d tests have missing p values. Check the original LAVA diagnostics.%n", rows - measured);
            if (missingDirection > 0) err.printf("WARNING. %d significant tests have missing rho. Their directions are unknown.%n", missingDirection);
            if (loci.stream().noneMatch(v -> v.hits > 0)) err.println("WARNING. No supplied test passed the selected family-wide threshold.");
            print(loci, out);
            if (out.checkError()) throw new IOException("Unable to write the hotspot table.");
            return 0;
        } catch (IOException | IllegalArgumentException | ArithmeticException e) {
            err.println("ERROR. " + e.getMessage());
            return 2;
        }
    }

    private static List<Locus> read(Path path, BigDecimal denominator, BigDecimal alpha) throws IOException {
        Map<String, Locus> loci = new HashMap<>();
        try (var reader = VisiumInputs.reader(path)) {
            String first = reader.readLine();
            if (first == null) throw new IOException("Missing tab-separated LAVA header.");
            String[] names = first.split("\\t", -1);
            Map<String, Integer> columns = new HashMap<>();
            for (int i = 0; i < names.length; i++)
                if (columns.putIfAbsent(names[i], i) != null) throw new IOException("Duplicate column " + names[i]);
            for (String name : List.of("locus", "phen1", "phen2", "rho", "p"))
                if (!columns.containsKey(name)) throw new IOException("Missing required column " + name);
            long lineNumber = 1;
            for (String line; (line = reader.readLine()) != null;) {
                lineNumber++;
                String[] row = line.split("\\t", -1);
                try {
                    if (row.length != names.length) throw new IllegalArgumentException("Unexpected number of columns.");
                    String id = label(row[columns.get("locus")]);
                    String a = label(row[columns.get("phen1")]);
                    String b = label(row[columns.get("phen2")]);
                    if (a.equals(b)) throw new IllegalArgumentException("A bivariate test requires two distinct traits.");
                    loci.computeIfAbsent(id, Locus::new).add(a, b, number(row[columns.get("p")]),
                            number(row[columns.get("rho")]), denominator, alpha);
                } catch (IllegalArgumentException e) {
                    throw new IOException(path + " at line " + lineNumber + ". " + e.getMessage(), e);
                }
            }
        }
        return new ArrayList<>(loci.values());
    }

    private static String label(String value) {
        if (value.isBlank() || value.equals("NA")) throw new IllegalArgumentException("Missing locus or trait identifier.");
        return value;
    }

    private static BigDecimal number(String value) {
        return value.isEmpty() || value.equals("NA") || value.equals("NaN") ? null : new BigDecimal(value);
    }

    private static void print(List<Locus> loci, PrintStream out) {
        loci.sort(Comparator.comparingInt((Locus v) -> v.hits).reversed().thenComparing(v -> v.id));
        out.println("rank\tlocus\tinput_pairs\tvalid_p\tsignificant\tpositive\tnegative\tzero\tmissing_direction\tmin_p");
        int previous = -1;
        int rank = 0;
        for (int i = 0; i < loci.size(); i++) {
            Locus v = loci.get(i);
            if (v.hits != previous) rank = i + 1;
            previous = v.hits;
            out.printf("%d\t%s\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%s%n", rank, v.id, v.pairs.size(), v.measured,
                    v.hits, v.positive, v.negative, v.zero, v.missingDirection, v.minP == null ? "NA" : v.minP.toString());
        }
    }
}
