/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.math.BigDecimal;
import java.math.RoundingMode;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.regex.Pattern;
import java.util.zip.GZIPOutputStream;
import jdistlib.Normal;
import static org.jlinalg.cli.LdscMungeColumns.*;

/** Signed GWAS preprocessing following the CBIIT 3.0.2 munge_sumstats operation. */
final class LdscMunge {
    static final String HELP = """
            ldsc-tools munge --sumstats GWAS.tsv[.gz] --out NEW [--merge-alleles PANEL.tsv[.gz]]
              [--N CONSTANT] [--signed-sumstats COLUMN,NULL] [--n-min N] [--info-min 0.9] [--maf-min 0.01]
              Supply whitespace columns SNP A1 A2 P and BETA, OR, LOG_ODDS or Z relative to A1.
              Use one N source (per-row N, N_CAS and N_CON, or --N). INFO and FRQ are optional.
              The panel must have unique SNP A1 A2. Verify build and ancestry before matching IDs.
              munge.sumstats.gz retains panel order with unmatched rows blank. No effect flips.
              Use complete.sumstats.gz for rg-batch. Read qc.tsv, manifest.yaml and WARNINGS.md.
              SKIP3. Restore missing inputs. FAIL2. Check the reported issue and retry with a new directory.
            """;
    private static final Pattern SPACE = Pattern.compile("\\s+");
    private static final Set<String> OPTIONS = Set.of("sumstats", "out", "merge-alleles", "N", "signed-sumstats",
            "n-min", "info-min", "maf-min");
    private static final String HEADER = "SNP\tA1\tA2\tZ\tN\n";

    private static final class Variant {
        final String reference;
        String pair;
        double p, effect, n, controls;
        Variant(String reference) { this.reference = reference; }
    }

    private enum Drop { MISSING, OFF_PANEL, INFO, FREQUENCY, P, ALLELES, DUPLICATE, LOW_N, MISMATCH }
    private final long[] excluded = new long[Drop.values().length];
    private final Map<String,Variant> variants = new LinkedHashMap<>();
    private final Map<String,String> options;
    private final Map<String,Object> manifest;
    private final List<String> warnings;
    private final boolean merge;
    private final double minInfo, minMaf;
    private long total, unusualInfo, invalidFrequency;
    private int count;
    private LdscMungeColumns columns;

    private LdscMunge(Map<String,String> options, Map<String,Object> manifest, List<String> warnings) throws IOException {
        this.options = options;
        this.manifest = manifest;
        this.warnings = warnings;
        merge = options.containsKey("merge-alleles");
        minInfo = finite(options.getOrDefault("info-min", "0.9"), "--info-min");
        minMaf = finite(options.getOrDefault("maf-min", "0.01"), "--maf-min");
        if (minInfo < 0 || minMaf < 0 || minMaf >= .5)
            throw new IOException("Require --info-min >= 0 and 0 <= --maf-min < 0.5");
    }

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help") || args[0].equals("-h")) {
            out.print(HELP);
            return 0;
        }
        try {
            var opts = FollowupSupport.options(args, OPTIONS);
            return VariantScoreAnalysis.execute("ldsc-tools", "munge", opts, out, err,
                    (dir, manifest, warnings) -> new LdscMunge(opts, manifest, warnings).execute(dir));
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. " + e.getMessage() + ". See ldsc-tools munge --help.");
            return 2;
        }
    }

    private void execute(Path dir) throws IOException {
        var input = AnalysisFileSupport.input(options, "sumstats");
        var panel = merge ? AnalysisFileSupport.input(options, "merge-alleles") : null;
        manifest.put("sumstats_sha256", input.sha256());
        if (merge) {
            manifest.put("panel_sha256", panel.sha256());
            readPanel(panel.path());
            manifest.put("panel_rows", variants.size());
        }
        readStudy(input.path());
        adjustSampleSizes();
        write(dir);
        input.check();
        if (merge) panel.check();
    }

    private static String[] header(BufferedReader reader) throws IOException {
        String line = reader.readLine();
        if (line == null || line.isBlank()) throw new IOException("Missing header");
        return SPACE.split(line.strip());
    }

    private static String[] fields(String line, int width, long number) throws IOException {
        String[] row = SPACE.split(line.strip());
        if (row.length != width) throw new IOException("Expected " + width + " fields on line " + number);
        return row;
    }

    private void readPanel(Path path) throws IOException {
        try (var in = FollowupSupport.textReader(path)) {
            List<String> names = Arrays.asList(header(in));
            for (String key : List.of("SNP", "A1", "A2"))
                if (Collections.frequency(names, key) != 1)
                    throw new IOException("Panel needs unique SNP A1 A2 columns");
            int id = names.indexOf("SNP"), a = names.indexOf("A1"), b = names.indexOf("A2");
            long number = 1;
            for (String line; (line = in.readLine()) != null;) {
                number++;
                if (line.isBlank()) continue;
                String[] row = fields(line, names.size(), number);
                if (absent(row[id]) || absent(row[a]) || absent(row[b]))
                    throw new IOException("Missing reference field on line " + number);
                String pair = (row[a] + row[b]).toUpperCase(Locale.ROOT);
                if (variants.putIfAbsent(row[id], new Variant(pair)) != null)
                    throw new IOException("Duplicate panel SNP " + row[id]);
            }
        }
        if (variants.isEmpty()) throw new IOException("Empty allele panel");
    }

    private void readStudy(Path path) throws IOException {
        try (var in = FollowupSupport.textReader(path)) {
            String[] names = header(in);
            columns = new LdscMungeColumns(names, options);
            manifest.put("selected_columns", columns.selected);
            manifest.put("effect_null", columns.nullValue);
            if (columns.info < 0 && options.containsKey("info-min"))
                throw new IOException("--info-min requires INFO");
            if (columns.frequency < 0 && options.containsKey("maf-min"))
                throw new IOException("--maf-min requires a frequency column");
            if (columns.info >= 0) manifest.put("info_min_inclusive", minInfo);
            else warnings.add("WARNING. No INFO filter applied. Verify imputation QC or supply INFO.");
            if (columns.frequency >= 0) manifest.put("maf_min_exclusive", minMaf);
            else warnings.add("WARNING. No MAF filter applied. Verify frequency QC or supply FRQ.");
            long number = 1;
            for (String line; (line = in.readLine()) != null;) {
                number++;
                if (line.isBlank()) continue;
                total++;
                try {
                    Drop drop = accept(fields(line, names.length, number));
                    if (drop != null) excluded[drop.ordinal()]++;
                    else count++;
                } catch (IOException e) {
                    throw new IOException("GWAS line " + number + ". " + e.getMessage(), e);
                }
            }
        }
        if (unusualInfo > 0) warnings.add("WARNING. " + unusualInfo + " INFO values outside [0,2]. Verify the selected column.");
        if (invalidFrequency > 0) warnings.add("WARNING. " + invalidFrequency + " frequencies outside [0,1]. Check the frequency scale.");
        if (excluded[Drop.P.ordinal()] > 0) warnings.add("WARNING. Excluded P outside (0,1]. Supply untransformed two-sided P values.");
        if (excluded[Drop.DUPLICATE.ordinal()] > 0)
            warnings.add("WARNING. Duplicate IDs found. Only the first QC-passing row enters sample-size filtering. Check qc.tsv.");
        if (count == 0) throw new IOException("No SNPs passed initial QC. Check missing data, alleles, P and panel overlap");
    }

    private Drop accept(String[] row) throws IOException {
        var c = columns;
        if (c.missing(row)) return Drop.MISSING;
        String id = row[c.id];
        double p = finite(row[c.p], "P");
        double effect = finite(row[c.effect], "effect");
        double n = c.n >= 0 ? positive(row[c.n], "N") : c.cases >= 0 ? positive(row[c.cases], "N_CAS") : c.constant;
        double controls = c.controls >= 0 ? positive(row[c.controls], "N_CON") : 0;
        double info = c.info < 0 || absent(row[c.info]) ? Double.NaN : finite(row[c.info], "INFO");
        double frq = c.frequency < 0 ? Double.NaN : finite(row[c.frequency], "FRQ");
        Variant v = variants.get(id);
        if (merge && v == null) return Drop.OFF_PANEL;
        if (info < 0 || info > 2) unusualInfo++;
        if (frq < 0 || frq > 1) invalidFrequency++;
        if (c.info >= 0 && !(info >= minInfo)) return Drop.INFO;
        if (c.frequency >= 0 && !(Math.min(frq, 1 - frq) > minMaf)) return Drop.FREQUENCY;
        if (p <= 0 || p > 1) return Drop.P;
        String pair = (row[c.a1] + row[c.a2]).toUpperCase(Locale.ROOT);
        if (!valid(pair)) return Drop.ALLELES;
        if (v == null) {
            v = new Variant(null);
            variants.put(id, v);
        }
        if (v.pair != null) return Drop.DUPLICATE;
        v.pair = pair;
        v.n = n;
        v.controls = controls;
        v.p = p;
        v.effect = effect;
        return null;
    }

    private static boolean valid(String pair) {
        if (pair.length() != 2) return false;
        int a = "ACGT".indexOf(pair.charAt(0)), b = "ACGT".indexOf(pair.charAt(1));
        return a >= 0 && b >= 0 && a != b && a + b != 3;
    }

    private static boolean matches(String pair, String ref) {
        if (!valid(ref)) return false;
        int a = "ACGT".indexOf(pair.charAt(0)), b = "ACGT".indexOf(pair.charAt(1));
        int x = "ACGT".indexOf(ref.charAt(0)), y = "ACGT".indexOf(ref.charAt(1));
        return (a == x && b == y) || (a == y && b == x)
                || (a + x == 3 && b + y == 3) || (a + y == 3 && b + x == 3);
    }

    private static double percentile(double[] sorted, int size, double q) {
        double position = q * (size - 1);
        int i = (int) position;
        double lo = sorted[i], hi = sorted[Math.min(i + 1, size - 1)];
        double delta = position - i;
        if (q == .5) return (lo + hi) / 2;
        return delta >= .5 ? hi - (hi - lo) * (1 - delta) : lo + (hi - lo) * delta;
    }

    private void adjustSampleSizes() throws IOException {
        if (columns.cases >= 0) {
            // Normalize by the mean case fraction among variants tied at the largest total N.
            double largest = 0, sum = 0;
            int ties = 0;
            for (Variant v : variants.values()) if (v.pair != null) {
                double totalN = v.n + v.controls;
                if (!Double.isFinite(totalN)) throw new IOException("Sample size overflow");
                if (totalN > largest) {
                    largest = totalN;
                    sum = 0;
                    ties = 0;
                }
                if (totalN == largest) {
                    sum += v.n / totalN;
                    ties++;
                }
            }
            double fraction = sum / ties;
            manifest.put("max_n_case_fraction", fraction);
            for (Variant v : variants.values()) if (v.pair != null) {
                double totalN = v.n + v.controls;
                v.n = totalN * (v.n / totalN) / fraction;
                if (!(v.n > 0 && Double.isFinite(v.n))) throw new IOException("Invalid adjusted sample size");
            }
        }
        double[] buffer = new double[count];
        double minimum = 0;
        if (columns.constant == 0) {
            if (options.containsKey("n-min")) minimum = positive(options.get("n-min"), "--n-min");
            else {
                int i = 0;
                for (Variant v : variants.values()) if (v.pair != null) buffer[i++] = v.n;
                Arrays.sort(buffer);
                minimum = percentile(buffer, count, .9) / 1.5;
            }
            manifest.put("n_min_inclusive", minimum);
        } else manifest.put("constant_n", columns.constant);
        int retained = 0;
        for (Variant v : variants.values()) if (v.pair != null) {
            if (v.n < minimum) {
                excluded[Drop.LOW_N.ordinal()]++;
                v.pair = null;
            } else buffer[retained++] = v.effect;
        }
        if (retained == 0) throw new IOException("No variants passed the sample-size filter. Check --n-min");
        Arrays.sort(buffer, 0, retained);
        double median = percentile(buffer, retained, .5);
        manifest.put("effect_median", median);
        if (!Double.isFinite(median) || Math.abs(median - columns.nullValue) > .1)
            throw new IOException("Signed statistic median " + median + " is too far from " + columns.nullValue
                    + ". Check the effect scale and --signed-sumstats COLUMN,NULL");
    }

    private static String rounded(double value) {
        if (value == 0) return Double.doubleToRawLongBits(value) < 0 ? "-0.000" : "0.000";
        return new BigDecimal(value).setScale(3, RoundingMode.HALF_EVEN).toPlainString();
    }

    private static BufferedWriter writer(Path path) throws IOException {
        return new BufferedWriter(new OutputStreamWriter(new GZIPOutputStream(Files.newOutputStream(path)),
                StandardCharsets.UTF_8));
    }

    private void write(Path dir) throws IOException {
        int complete = 0;
        double sumChi = 0;
        try (var all = writer(dir.resolve("munge.sumstats.gz"));
             var kept = writer(dir.resolve("complete.sumstats.gz"))) {
            all.write(HEADER);
            kept.write(HEADER);
            for (var entry : variants.entrySet()) {
                String id = entry.getKey();
                Variant v = entry.getValue();
                if (merge && v.pair != null && !matches(v.pair, v.reference)) {
                    excluded[Drop.MISMATCH.ordinal()]++;
                    v.pair = null;
                }
                if (v.pair == null) {
                    if (merge) all.write(id + "\t\t\t\t\n");
                    continue;
                }
                // sqrt(chi-square inverse survival, df=1). Log probabilities avoid P/2 underflow.
                double z = v.p == 1 ? 0 : Normal.quantile(Math.log(v.p) - Math.log(2), 0, 1, false, true);
                if (v.effect < columns.nullValue) z = -z;
                if (!Double.isFinite(z)) throw new IOException("Nonfinite Z for " + id);
                String n = rounded(v.n);
                if (n.equals("0.000")) throw new IOException("Sample size rounds to zero for " + id);
                String line = id + "\t" + v.pair.charAt(0) + "\t" + v.pair.charAt(1) + "\t"
                        + rounded(z) + "\t" + n + "\n";
                all.write(line);
                kept.write(line);
                complete++;
                sumChi += z * z;
            }
        }
        if (complete == 0) throw new IOException("No panel allele matches. Check reference build, IDs and allele columns");
        if (complete + Arrays.stream(excluded).sum() != total) throw new IOException("Inconsistent QC totals");
        int blanks = merge ? variants.size() - complete : 0;
        StringBuilder qc = new StringBuilder("metric\trows\ninput\t").append(total).append('\n');
        for (Drop d : Drop.values())
            qc.append("excluded_").append(d.name().toLowerCase(Locale.ROOT)).append('\t').append(excluded[d.ordinal()]).append('\n');
        qc.append("complete\t").append(complete).append("\npanel_blanks\t").append(blanks).append('\n');
        Files.writeString(dir.resolve("qc.tsv"), qc);
        manifest.put("input_rows", total);
        manifest.put("complete_rows", complete);
        manifest.put("panel_blanks", blanks);
        manifest.put("mean_chi_square_unrounded", sumChi / complete);
        if (blanks > 0) warnings.add("WARNING. " + blanks + " blank panel rows, including "
                + excluded[Drop.MISMATCH.ordinal()] + " allele mismatches. Check build and IDs. Use complete.sumstats.gz for rg-batch.");
        if (sumChi / complete < 1.02) warnings.add("WARNING. Mean chi-square is below 1.02. Check power and P-value calibration.");
    }
}
