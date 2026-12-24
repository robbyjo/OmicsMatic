/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.math.BigDecimal;
import java.nio.file.*;
import java.util.*;
import java.util.regex.Pattern;
import static org.jlinalg.cli.FollowupSupport.textReader;
import static org.jlinalg.cli.LdscStratifiedPlan.number;
import static org.jlinalg.cli.LdscStratifiedPlan.part;

/** P092 4.1post_process.R reads the first coefficient and the rounded, observed-scale log estimate. */
final class LdscTauOriginal {
    record Data(double sd, long reference, long rows, double h2, double[] deletes,
                Double enrichment, Double enrichmentSe, Double enrichmentP) {}
    private record Panel(String name, double sd, long rows, long[] byChr) {}
    private record Results(int width, Double enrichment, Double se, Double p) {}
    private static final Pattern SPACE = Pattern.compile("\\s+");
    private static final Pattern H2 = Pattern.compile("Total Observed scale h2:\\s*(\\S+)\\s+\\(\\s*([^\\s()]+)\\s*\\)");
    private final Map<Path,AnalysisFileSupport.Pin> files = new LinkedHashMap<>();
    private final Map<String,Panel> panels = new HashMap<>();
    private final Map<String,long[]> counts = new HashMap<>();
    private boolean generic;

    Data read(Path prefix, String column, String annotChr, String mChr) throws IOException {
        if (!annotChr.contains("@") || !mChr.contains("@"))
            throw new IOException("Use @ in each chromosome prefix for annotations and M");
        var summary = results(pin(prefix + ".results"), column);
        double h2 = observed(pin(prefix + ".log"));
        double[] deletes = coefficients(pin(prefix + ".part_delete"), summary.width());
        var panel = panels.get(annotChr);
        if (panel == null) {
            panel = annotations(annotChr);
            panels.put(annotChr, panel);
        }
        if (column.equals("L2_0")) generic = true;
        else if (!column.equals(panel.name() + "L2_0"))
            throw new IOException("First Category " + column + " disagrees with annotation " + panel.name());
        long[] m = counts.get(mChr);
        if (m == null) {
            m = commonCounts(mChr);
            counts.put(mChr, m);
        }
        long reference = 0;
        for (int i = 0; i < m.length; i++) {
            if (m[i] > panel.byChr()[i])
                throw new IOException("Common M exceeds all annotation rows on chromosome " + (i+1));
            reference += m[i];
        }
        return new Data(panel.sd(), reference, panel.rows(), h2, deletes, summary.enrichment(), summary.se(), summary.p());
    }

    private Path pin(String name) throws IOException {
        Path path = Path.of(name).toAbsolutePath().normalize();
        if (!files.containsKey(path)) files.put(path, AnalysisFileSupport.Pin.read(path));
        return path;
    }

    void verify(Map<String,Object> meta) throws IOException {
        var hashes = new LinkedHashMap<String,String>();
        for (var file : files.values()) {
            file.check();
            if (!file.sha256().equals(FollowupSupport.hash(file.path())))
                throw new IOException("Input changed during analysis: " + file.path());
            hashes.put(file.path().toString(), file.sha256());
        }
        meta.put("reference_sha256", hashes);
        if (generic) meta.put("generic_ldsc_column_warning",
                "L2_0 does not name the annotation. Verify the first LD panel against the original run.");
    }

    private static String[] fields(String line, Path file) throws IOException {
        if (line == null || line.isBlank() || line.indexOf('\ufffd') >= 0)
            throw new IOException("Missing or malformed row in " + file);
        return SPACE.split(line.strip());
    }

    private static Results results(Path file, String column) throws IOException {
        try (var in = textReader(file)) {
            var names = List.of(fields(in.readLine(), file));
            int e = names.indexOf("Enrichment"), s = names.indexOf("Enrichment_std_error"), p = names.indexOf("Enrichment_p");
            if (!names.get(0).equals("Category") || new HashSet<>(names).size() != names.size() || Math.min(e, Math.min(s, p)) < 0)
                throw new IOException("Require Category first and unique Enrichment, Enrichment_std_error and Enrichment_p in " + file);
            Set<String> seen = new HashSet<>();
            Double[] target = null;
            for (String line; (line = in.readLine()) != null;) {
                var row = fields(line, file);
                if (row.length != names.size() || row[0].equals("NA") || !seen.add(row[0]))
                    throw new IOException("Check result width and unique categories in " + file);
                if (target == null && !column.equals(row[0]))
                    throw new IOException("Expected " + column + " as first Category in " + file);
                Double[] values = new Double[row.length];
                for (int j = 1; j < row.length; j++) {
                    if ((j == e || j == s || j == p) && row[j].equals("NA")) continue;
                    values[j] = number(row[j], names.get(j));
                }
                if (values[p] != null && (values[p] < 0 || values[p] > 1))
                    throw new IOException("Enrichment_p outside [0,1] in " + file);
                if (target == null) target = values;
            }
            if (target == null) throw new IOException("Missing target row in " + file);
            if (target[s] != null && target[s] < 0) throw new IOException("Negative target enrichment SE in " + file);
            return new Results(seen.size(), target[e], target[s], target[p]);
        }
    }

    private static double observed(Path file) throws IOException {
        Double value = null;
        try (var in = textReader(file)) {
            for (String line; (line = in.readLine()) != null;) {
                line = line.strip();
                if (!line.startsWith("Total Observed scale h2:")) continue;
                var match = H2.matcher(line);
                if (value != null || !match.matches())
                    throw new IOException("Duplicate or malformed observed h2 in " + file);
                value = number(match.group(1), "observed h2");
                if (value <= 0 || number(match.group(2), "observed h2 SE") < 0)
                    throw new IOException("Expected positive observed h2 and nonnegative SE in " + file);
            }
        }
        if (value == null) throw new IOException("Missing Total Observed scale h2 in " + file);
        return value;
    }

    private static double[] coefficients(Path file, int width) throws IOException {
        double[] values = new double[200];
        try (var in = textReader(file)) {
            for (int i = 0; i < values.length; i++) {
                var row = fields(in.readLine(), file);
                if (row.length != width) throw new IOException("Delete width disagrees with .results at block " + (i+1));
                for (int j = 0; j < width; j++) {
                    double x = number(row[j], "delete coefficient");
                    if (j == 0) values[i] = x;
                }
            }
            if (in.readLine() != null) throw new IOException("Expected exactly 200 delete rows in " + file);
        }
        return values;
    }

    private long[] commonCounts(String prefix) throws IOException {
        long[] m = new long[22];
        for (int chr = 1; chr <= 22; chr++) {
            Path file = pin(part(prefix, chr) + ".l2.M_5_50");
            try (var in = textReader(file)) {
                String[] v = fields(in.readLine(), file);
                if (v.length != 1 || in.readLine() != null || number(v[0], "common M") <= 0)
                    throw new IOException("Expected one positive common M in " + file);
                m[chr-1] = new BigDecimal(v[0]).longValueExact();
            } catch (ArithmeticException ex) {
                throw new IOException("Expected a whole SNP count in " + file, ex);
            }
        }
        return m;
    }

    // Center on each chromosome before pooling the residual sums of squares. No MAF filter here.
    private Panel annotations(String prefix) throws IOException {
        String name = null;
        var ids = new HashSet<String>();
        long[] sizes = new long[22];
        long rows = 0;
        double ss = 0;
        for (int chr = 1; chr <= 22; chr++) {
            String base = part(prefix, chr) + ".annot";
            Path file = pin(Files.isRegularFile(Path.of(base + ".gz")) ? base + ".gz" : base);
            try (var in = textReader(file)) {
                var h = List.of(fields(in.readLine(), file));
                if (h.size() != 5 || new HashSet<>(h).size() != 5 || !h.get(0).equals("CHR") || !h.get(3).equals("CM")
                        || !h.subList(1,3).containsAll(List.of("BP","SNP")) || name != null && !h.get(4).equals(name))
                    throw new IOException("Expected CHR, BP/SNP, CM and the same single target in " + file);
                name = h.get(4);
                int snp = h.indexOf("SNP"), bp = h.indexOf("BP");
                double mean = 0, origin = 0;
                long n = 0;
                for (String line; (line = in.readLine()) != null;) {
                    String[] r = fields(line, file);
                    if (r.length != 5 || AnalysisFileSupport.positive(r[0], "CHR") != chr
                            || r[snp].equals("NA") || r[snp].equals(".") || !ids.add(r[snp]))
                        throw new IOException("Check annotation width, chromosome and unique SNPs at " + file + ":" + (n+2));
                    AnalysisFileSupport.positive(r[bp], "BP");
                    number(r[3], "CM");
                    double x = number(r[4], name);
                    if (n == 0) origin = x;
                    x -= origin;
                    double delta = x - mean;
                    mean += delta / ++n;
                    ss += delta * (x - mean);
                }
                if (n < 2) throw new IOException("Need at least two annotation rows in " + file);
                rows += n;
                sizes[chr-1] = n;
            }
        }
        double sd = Math.sqrt(ss / (rows - 22));
        if (!Double.isFinite(sd) || sd <= 0) throw new IOException("Require positive pooled within-chromosome SD for " + prefix);
        return new Panel(name, sd, rows, sizes);
    }
}
