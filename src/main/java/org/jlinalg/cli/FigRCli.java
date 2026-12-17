/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Path;
import java.util.*;
import jdistlib.Normal;
import org.apache.commons.csv.CSVFormat;
import org.apache.commons.csv.CSVParser;
import org.apache.commons.math3.stat.ranking.NaturalRanking;
import static org.jlinalg.cli.AnalysisFileSupport.*;

/** Statistical scoring step of the P153 FigR notebook on supplied matrices and matched draws. */
final class FigRCli {
    private FigRCli() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args[0].equals("--help")) {
            out.println("""
                    figr score --rna RNA.tsv --atac ATAC.tsv --pairs PAIRS.tsv --background MATCHES.tsv --out NEW
                      Matrices begin with gene_id or peak_id followed by identical ordered cell IDs.
                      Pairs have gene_id and peak_id. Matches have peak_id then bg1 through bg100,
                      containing prepared accessibility/GC-matched peak IDs in original draw order.
                      Writes scores.tsv with Spearman rObs, background sample SD and mean, and 1-pnorm.
                      SKIP3 missing file. FAIL2 invalid data. Read WARNINGS.md and docs/literature/figr.md.""");
            return 0;
        }
        try {
            if (!args[0].equals("score")) throw new IOException("Choose score");
            var opts = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length),
                    Set.of("rna", "atac", "pairs", "background", "out"));
            return VariantScoreAnalysis.execute("figr", "score", opts, out, err,
                    (dir, m, w) -> score(opts, dir, m, w));
        } catch (Exception ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See figr --help.");
            return 2;
        }
    }

    private record Ranks(double[] values, double norm) {
        static Ranks of(double[] data) {
            double[] ranks = new NaturalRanking().rank(data);
            double center = (data.length + 1.0) / 2;
            double ss = 0;
            for (int i = 0; i < ranks.length; i++) {
                ranks[i] -= center;
                ss += ranks[i] * ranks[i];
            }
            return new Ranks(ranks, Math.sqrt(ss));
        }

        double cor(Ranks other) {
            if (norm == 0 || other.norm == 0) return Double.NaN;
            double dot = 0;
            for (int i = 0; i < values.length; i++) dot += values[i] * other.values[i];
            return Math.min(1, Math.max(-1, dot / (norm * other.norm)));
        }
    }

    private static String id(String s) throws IOException {
        if (s.isBlank() || !s.equals(s.strip()) || s.chars().anyMatch(Character::isISOControl))
            throw new IOException("Supply nonblank IDs without surrounding spaces or control characters");
        return s;
    }

    private static <T> T lookup(Map<String,T> map, String name, String kind) throws IOException {
        T value = map.get(id(name));
        if (value == null) throw new IOException("Supply the missing " + kind + " for " + name);
        return value;
    }

    private record Matrix(List<String> cells, Map<String,Ranks> rows) {}

    // TDF normally strips whitespace, which can silently change cell or feature identity.
    private static CSVParser table(Path file, String... required) throws IOException {
        var table = CSVFormat.TDF.builder().setHeader().setSkipHeaderRecord(true)
                .setIgnoreSurroundingSpaces(false).get().parse(FollowupSupport.textReader(file));
        var h = table.getHeaderNames();
        if (!h.containsAll(List.of(required)) || h.stream().anyMatch(String::isBlank)
                || h.size() != new HashSet<>(h).size()) {
            table.close();
            throw new IOException("Supply unique, nonblank columns including " + Arrays.toString(required));
        }
        return table;
    }

    private static Matrix matrix(Path file, String key) throws IOException {
        try (var in = table(file, key)) {
            var h = in.getHeaderNames();
            if (!key.equals(h.get(0)) || h.size() < 3)
                throw new IOException("Start with " + key + " followed by at least two cell IDs");
            var cells = h.subList(1, h.size());
            for (String cell : cells) id(cell);
            var rows = new HashMap<String,Ranks>();
            for (var row : in) {
                String label = id(field(row, key));
                double[] x = new double[cells.size()];
                for (int i = 0; i < x.length; i++) {
                    double v = number(row.get(i + 1), label);
                    x[i] = v == 0 ? 0 : v; // R treats signed zero as a tie.
                }
                if (rows.put(label, Ranks.of(x)) != null) throw new IOException("Duplicate " + key + " " + label);
            }
            if (rows.isEmpty()) throw new IOException("No rows in " + file);
            return new Matrix(cells, rows);
        }
    }

    private static Map<String,Ranks[]> matches(Path file, Matrix atac) throws IOException {
        try (var in = table(file, "peak_id")) {
            var h = in.getHeaderNames();
            if (h.size() != 101 || !h.get(0).equals("peak_id"))
                throw new IOException("Provide peak_id and the 100 P153 background draws bg1 through bg100");
            for (int i = 1; i <= 100; i++) if (!h.get(i).equals("bg" + i))
                throw new IOException("Expected ordered background column bg" + i);
            var rows = new HashMap<String,Ranks[]>();
            for (var row : in) {
                String peak = id(field(row, "peak_id"));
                lookup(atac.rows, peak, "ATAC row");
                var draws = new Ranks[100];
                for (int i = 0; i < draws.length; i++)
                    draws[i] = lookup(atac.rows, row.get(i + 1), "background ATAC row");
                if (rows.put(peak, draws) != null) throw new IOException("Duplicate background row for " + peak);
            }
            return rows;
        }
    }

    private static void score(Map<String,String> opts, Path dir, Map<String,Object> m, List<String> warnings)
            throws IOException {
        Pin a = input(opts, "atac"), r = input(opts, "rna"), p = input(opts, "pairs"), b = input(opts, "background");
        Matrix atac = matrix(a.path(), "peak_id"), rna = matrix(r.path(), "gene_id");
        if (!atac.cells.equals(rna.cells)) throw new IOException("Match the RNA and ATAC cell IDs and order");
        var bg = matches(b.path(), atac);
        long n = 0, constant = 0, zero = 0;
        try (var pairs = table(p.path(), "gene_id", "peak_id");
             var out = VariantScoreAnalysis.output(dir, "scores.tsv", "gene_id", "peak_id", "rObs", "rBgSD", "rBgMean", "pvalZ")) {
            double[] draws = new double[100];
            for (var row : pairs) {
                String gene = field(row, "gene_id"), peak = field(row, "peak_id");
                Ranks x = lookup(rna.rows, gene, "RNA row");
                double observed = x.cor(lookup(atac.rows, peak, "ATAC row"));
                var matches = lookup(bg, peak, "background row");
                boolean identical = true;
                for (int j = 0; j < draws.length; j++) {
                    draws[j] = x.cor(matches[j]);
                    if (draws[j] != draws[0]) identical = false;
                    if (Double.isNaN(draws[j]))
                        throw new IOException("Undefined background correlation for " + gene + " and " + peak
                                + " at bg" + (j + 1) + ". Check constant RNA rows and matched ATAC rows");
                }
                // Avoid creating a spurious SD when rounding (100 * rho) / 100.
                double mean = identical ? draws[0] : Arrays.stream(draws).average().orElseThrow();
                double ss = 0;
                for (double d : draws) ss += (d - mean) * (d - mean);
                double sd = Math.sqrt(ss / (draws.length - 1));
                n++;
                if (sd == 0) zero++;
                if (Double.isNaN(observed)) {
                    constant++;
                    out.printRecord(gene, peak, "NA", sd, mean, "NA");
                } else {
                    // P153 subtracts the lower-tail CDF. For sd=0, R uses a step at the mean.
                    double tail = sd == 0 ? (observed < mean ? 1 : 0)
                            : 1 - Normal.cumulative(observed, mean, sd, true, false);
                    out.printRecord(gene, peak, observed, sd, mean, tail);
                }
            }
        }
        if (n == 0) throw new IOException("Supply at least one gene_id and peak_id pair");
        a.check(); r.check(); p.check(); b.check();
        m.put("input_sha256", Map.of("rna", r.sha256(), "atac", a.sha256(), "pairs", p.sha256(), "background", b.sha256()));
        m.put("engine", "Java P153 FigR 0.1.0 Spearman scoring");
        m.put("cells", rna.cells.size());
        m.put("pairs", n);
        m.put("draws_per_peak", 100);
        m.put("undefined_observed", constant);
        m.put("zero_background_sd", zero);
        if (constant > 0) warnings.add(constant + " constant target rows yielded NA rObs and pvalZ. Review these pairs before use.");
        if (zero > 0) warnings.add(zero + " pairs have zero background SD. Review matches before interpreting the degenerate tail values.");
        warnings.add("Verify the supplied accessibility and GC matches. pvalZ uses 1-pnorm without multiple-testing correction and may round to zero.");
    }
}
