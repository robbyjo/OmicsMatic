/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.StandardOpenOption;
import java.util.ArrayList;
import java.util.Comparator;
import java.util.HashSet;
import java.util.List;
import java.util.Locale;
import java.util.Set;
import java.util.TreeMap;
import java.util.regex.Pattern;

/** SMTpred ldsc_wrapper.py (563ba907), extract_h2_rg and its two result writers. */
final class SmtLogs {
    private SmtLogs() {}

    private static final String READING = "Reading summary statistics from ";
    private static final String H2 = "Total Observed scale h2";
    private static final Pattern ESTIMATE = Pattern.compile("Total Observed scale h2:\\s*(\\S+)\\s+\\(\\s*(\\S+?)\\s*\\)");
    private static final String HEADER = "p1 p2 rg se z p h2_obs h2_obs_se h2_int h2_int_se gcov_int gcov_int_se";
    private static final String FILE = "(.+?\\.sumstats\\.gz)\\s+";
    private static final Pattern ROW = Pattern.compile(FILE + FILE + "(.+)");

    private record Estimate(double value, double se) {}

    static void extract(List<Path> logs, List<String> traits, Path output, List<String> warnings) throws IOException {
        var names = new HashSet<>(traits);
        if (logs.isEmpty() || logs.size() != traits.size() || names.size() != traits.size())
            throw new IOException("Supply one LDSC log per distinct trait in trait order");
        var estimates = new TreeMap<String,Estimate>();
        var pairs = new HashSet<Set<String>>();
        var rg = new StringBuilder();
        int reported = 0;
        for (int i = 0; i < logs.size(); i++) {
            String trait = traits.get(i);
            var pin = AnalysisFileSupport.Pin.read(logs.get(i));
            var values = new ArrayList<Estimate>();
            boolean identified = false, table = false;
            try (var reader = Files.newBufferedReader(pin.path())) {
                String line;
                int number = 0;
                while ((line = reader.readLine()) != null) {
                    number++;
                    line = line.strip();
                    if (line.isEmpty()) continue;
                    String where = pin.path().getFileName() + " line " + number;
                    if (line.startsWith(READING)) {
                        String name = name(line.substring(READING.length()).replaceFirst("\\s+\\.\\.\\.$", ""));
                        if (table || !names.contains(name) || (!identified && !name.equals(trait)))
                            throw new IOException("Unexpected LDSC trait " + name + " in " + where + ". Check log order for " + trait);
                        identified = true;
                    } else if (line.startsWith(H2)) {
                        var m = ESTIMATE.matcher(line);
                        if (!identified || table || !m.matches()) throw new IOException("Invalid observed h2 in " + where);
                        double value = AnalysisFileSupport.number(m.group(1), "observed h2 in " + where);
                        double se = AnalysisFileSupport.number(m.group(2), "h2 SE in " + where);
                        if (se < 0) throw new IOException("Negative h2 SE in " + where);
                        values.add(new Estimate(value, se));
                    } else if (line.matches("p1\\s+p2\\s+.*")) {
                        if (!identified || table || !line.replaceAll("\\s+", " ").equals(HEADER))
                            throw new IOException("Invalid or duplicate observed-scale LDSC summary header in " + where);
                        table = true;
                    } else if (table && !line.startsWith("Analysis finished") && !line.startsWith("Total time elapsed")) {
                        if (correlation(line, where, trait, names, pairs, rg)) reported++;
                    } else if (!table && line.contains(".sumstats.gz") && ROW.matcher(line).matches()) {
                        throw new IOException("Missing LDSC correlation header before " + where);
                    }
                }
            }
            pin.check();
            if (!identified || values.isEmpty())
                throw new IOException("Missing first trait or observed h2 for " + trait + ". Supply the complete LDSC log");
            // The wrapper attributes ALL h2 lines to the first trait, even those printed for later phenotypes.
            values.sort(Comparator.comparingDouble(Estimate::value));
            Estimate selected = values.get(values.size() / 2);
            estimates.put(trait, selected);
            if (selected.value() <= 0)
                warnings.add("WARNING. Nonpositive observed h2 for " + trait + ". Check the LDSC fit before weighting.");
        }
        long required = (long) traits.size() * (traits.size() - 1) / 2;
        if (reported < required)
            warnings.add("WARNING. Missing rG for " + (required - reported) + " of " + required
                    + " trait pairs. No value was substituted. Review the LDSC logs and restore valid correlations before weighting.");
        var h2 = new StringBuilder();
        estimates.forEach((trait, e) -> h2.append(trait).append('\t').append(python(e.value()))
                .append('\t').append(python(e.se())).append('\n'));
        Files.writeString(output.resolve("ldsc_h2s.txt"), h2, StandardOpenOption.CREATE_NEW);
        Files.writeString(output.resolve("ldsc_rgs.txt"), rg, StandardOpenOption.CREATE_NEW);
    }

    private static String name(String path) throws IOException {
        String base = path.substring(Math.max(path.lastIndexOf('/'), path.lastIndexOf('\\')) + 1);
        if (!base.endsWith(".sumstats.gz")) throw new IOException("Expected a .sumstats.gz path in the LDSC log");
        return base.substring(0, base.length() - ".sumstats.gz".length());
    }

    private static boolean correlation(String line, String where, String trait, Set<String> names,
                                       Set<Set<String>> pairs, StringBuilder rg) throws IOException {
        var row = ROW.matcher(line);
        if (!row.matches()) throw new IOException("Malformed LDSC correlation row in " + where);
        String a = name(row.group(1)), b = name(row.group(2));
        if (!a.equals(trait) || !names.contains(b)) throw new IOException("Unexpected trait pair in " + where);
        boolean self = a.equals(b);
        if (!pairs.add(self ? Set.of(a) : Set.of(a, b))) throw new IOException("Duplicate LDSC pair " + a + ", " + b);
        String[] x = row.group(3).split("\\s+");
        if (x.length != 10) throw new IOException("Expected twelve LDSC columns in " + where);
        boolean missing = x[0].equals("NA");
        boolean failed = missing && x[4].equals("NA");
        for (int i = 0; i < x.length; i++) {
            if ((failed || (missing && i < 4)) && x[i].equals("NA")) continue;
            if (failed || (missing && i < 4)) throw new IOException("Incomplete LDSC missing values in " + where);
            // A self comparison can have zero jackknife SE and an infinite Z.
            if (i == 2 && x[i].matches("[+-]?inf")) continue;
            double v = AnalysisFileSupport.number(x[i], "LDSC statistic in " + where);
            if ((i % 2 == 1 && v < 0) || (i == 3 && v > 1))
                throw new IOException("Invalid LDSC SE or P in " + where);
        }
        if (self || missing) return false;
        rg.append(a).append('\t').append(b).append('\t').append(x[0]).append('\t')
                .append(x[1]).append('\t').append(x[3]).append('\n');
        return true;
    }

    // Python 2 str(float) uses 12 significant digits. The rG table instead keeps the displayed tokens.
    private static String python(double x) {
        String s = String.format(Locale.ROOT, "%.12g", x);
        int e = s.indexOf('e');
        String mantissa = e < 0 ? s : s.substring(0, e);
        if (mantissa.contains(".")) mantissa = mantissa.replaceFirst("\\.?0+$", "");
        if (e >= 0) return mantissa + s.substring(e);
        return mantissa.contains(".") ? mantissa : mantissa + ".0";
    }
}
