/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.jlinalg.cli.FollowupSupport.textReader;

import java.io.BufferedReader;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.StandardOpenOption;
import java.util.*;
import java.util.regex.Pattern;

/** Known species percentages from P054 scripts 00 and 01, starting with absolute coverage. */
final class SinglemKnown {
    private SinglemKnown() { }

    private static final String LONG = "sample\tcoverage\ttaxonomy";
    private static final Pattern NUMBER = Pattern.compile(
            "\\+?(?:[0-9]+(?:\\.[0-9]*)?|\\.[0-9]+)(?:[eE][+-]?[0-9]+)?");
    private static final Pattern BASES = Pattern.compile("[0-9]+");
    private static final Pattern EMPTY = Pattern.compile("s__\\s*(?:;|$)");
    private static final double SCALE = 100_000_000d;
    private final Map<String, Long> bases = new LinkedHashMap<>();
    private final Map<String, Profile> profiles = new LinkedHashMap<>();
    private long rows, speciesRows, empty;

    static long calculate(Path profiles, Path samples, Path out, List<String> warnings) throws IOException {
        var analysis = new SinglemKnown();
        analysis.metadata(samples);
        analysis.read(profiles);
        return analysis.report(out, warnings);
    }

    private static boolean label(String s) {
        return !s.isBlank() && s.equals(s.strip()) && s.chars().noneMatch(c ->
                Character.isISOControl(c) || c == '\ufffd' || c == '\ufeff' || c == '\u2028' || c == '\u2029');
    }

    private void metadata(Path file) throws IOException {
        try (var in = textReader(file)) {
            String header = in.readLine();
            if (header == null) throw new IOException("Empty sample table.");
            var names = Arrays.asList(header.split("\t", -1));
            int id = names.indexOf("flat_name"), size = names.indexOf("after_total_bases");
            if (id < 0 || size < 0 || names.stream().anyMatch(s -> !label(s))
                    || names.size() != new HashSet<>(names).size())
                throw new IOException("Expected distinct sample columns including flat_name and after_total_bases.");
            long line = 1;
            for (String row; (row = in.readLine()) != null;) {
                line++;
                String[] fields = row.split("\t", -1);
                if (fields.length != names.size() || !label(fields[id]))
                    throw new IOException("Invalid sample row or flat_name at line " + line);
                try {
                    if (!BASES.matcher(fields[size]).matches()) throw new NumberFormatException();
                    if (bases.put(fields[id], Long.parseLong(fields[size])) != null)
                        throw new IOException("Duplicate flat_name at line " + line + ": " + fields[id]);
                } catch (NumberFormatException e) {
                    throw new IOException("Expected a nonnegative integer after_total_bases at line " + line);
                }
            }
        }
    }

    private static double coverage(String value, long line) throws IOException {
        if (NUMBER.matcher(value).matches()) {
            double x = Double.parseDouble(value);
            if (Double.isFinite(x) && (x != 0 || value.split("[Ee]", 2)[0].chars().noneMatch(c -> c >= '1' && c <= '9')))
                return x;
        }
        throw new IOException("Expected finite nonnegative coverage at profile line " + line);
    }

    // Compensated sums reduce order-dependent error near the coverage filter.
    private static final class Sum {
        double sum, correction;
        void add(double x) throws IOException {
            double next = sum + x;
            if (!Double.isFinite(next)) throw new IOException("Coverage sum overflow.");
            correction += sum >= x ? (sum - next) + x : (x - next) + sum;
            sum = next;
        }
        double value() { return sum + correction; }
    }

    private static final class Profile {
        final Sum root = new Sum(), species = new Sum();
        long rounded;
        void add(double x, boolean match) throws IOException {
            root.add(x);
            if (match) species.add(x);
        }
        double annotation() { return 100 * (species.value() / root.value()); }
        void addRelative(double x) {
            if (x == 0) return;
            // R round(x/sum(x)*100, digits=8): compare both decimal neighbours, ties to even.
            double percent = x / root.value() * 100;
            long lower = (long) Math.floor(percent * SCALE);
            double left = percent - lower / SCALE, right = (lower + 1) / SCALE - percent;
            rounded += left > right || (left == right && (lower & 1) != 0) ? lower + 1 : lower;
        }
    }

    private boolean lineage(String text, Set<String> seen) throws IOException {
        rows++;
        if (!label(text) || !seen.add(text))
            throw new IOException("Invalid or duplicate lineage at profile line " + (rows + 1));
        // Use the authors' literal substring rule, including unlabelled s__ occurrences.
        boolean match = text.contains("s__");
        if (match) {
            speciesRows++;
            if (EMPTY.matcher(text).find()) empty++;
        }
        return match;
    }

    private void read(Path file) throws IOException {
        try (var in = textReader(file)) {
            String header = in.readLine();
            if (LONG.equals(header)) {
                readLong(in);
            } else if (header != null && header.startsWith("Lineage\t")) {
                String[] names = header.split("\t", -1);
                Profile[] columns = new Profile[names.length - 1];
                for (int i = 1; i < names.length; i++) {
                    columns[i - 1] = new Profile();
                    if (!label(names[i]) || names[i].equals("Lineage")
                            || profiles.put(names[i], columns[i - 1]) != null)
                        throw new IOException("Invalid or duplicate Lineage sample column " + (i + 1));
                }
                // Two scans avoid retaining a large sample-by-lineage matrix in memory.
                wide(in, columns, false);
                try (var second = textReader(file)) {
                    if (!header.equals(second.readLine())) throw new IOException("Profile header changed while reading.");
                    wide(second, columns, true);
                }
            } else {
                throw new IOException("Expected sample, coverage, taxonomy or Lineage followed by sample columns.");
            }
        }
    }

    private void readLong(BufferedReader in) throws IOException {
        var seen = new HashSet<String>();
        var amounts = new ArrayList<Double>();
        String previous = null;
        Profile profile = null;
        for (String row; (row = in.readLine()) != null;) {
            String[] f = row.split("\t", -1);
            if (f.length != 3 || !label(f[0])) throw new IOException("Invalid profile row at line " + (rows + 2));
            if (!f[0].equals(previous)) {
                if (profile != null) amounts.forEach(profile::addRelative);
                amounts.clear();
                seen.clear();
                profile = new Profile();
                previous = f[0];
                if (profiles.put(previous, profile) != null)
                    throw new IOException("Keep all rows of sample " + previous + " in a single block.");
            }
            boolean match = lineage(f[2], seen);
            double x = coverage(f[1], rows + 1);
            profile.add(x, match);
            if (match) amounts.add(x);
        }
        if (profile != null) amounts.forEach(profile::addRelative);
    }

    private void wide(BufferedReader in, Profile[] columns, boolean relative) throws IOException {
        var seen = new HashSet<String>();
        long line = 1;
        for (String row; (row = in.readLine()) != null;) {
            line++;
            int tab = row.indexOf('\t');
            if (tab < 1) throw new IOException("Expected tab-separated Lineage row at line " + line);
            String name = row.substring(0, tab);
            boolean match = relative ? name.contains("s__") : lineage(name, seen);
            if (relative && !match) continue;
            int begin = tab + 1;
            for (int i = 0; i < columns.length; i++) {
                int end = row.indexOf('\t', begin);
                if ((end == -1) != (i == columns.length - 1))
                    throw new IOException("Wrong field count at profile line " + line);
                if (end == -1) end = row.length();
                // Most cells in the deposit are zero.
                if (!(end - begin == 1 && row.charAt(begin) == '0')
                        && !(end - begin == 3 && row.startsWith("0.0", begin))) {
                    double x = coverage(row.substring(begin, end), line);
                    if (relative) columns[i].addRelative(x);
                    else columns[i].add(x, match);
                }
                begin = end + 1;
            }
        }
        if (relative && line != rows + 1) throw new IOException("Profile row count changed while reading.");
    }

    private long report(Path out, List<String> warnings) throws IOException {
        int profileOnly = 0, metadataOnly = 0, lowCoverage = 0, lowBases = 0, zero = 0, retained = 0;
        var root = new Sum();
        var species = new Sum();
        var annotations = new Sum();
        try (var writer = Files.newBufferedWriter(out.resolve("fractions.tsv"), StandardOpenOption.CREATE_NEW)) {
            writer.write("flat_name\troot_coverage\tspecies_coverage\tspecies_annotation\tspeciesfrac\tafter_total_bases\tretained\n");
            for (var entry : profiles.entrySet()) {
                String id = entry.getKey();
                Profile p = entry.getValue();
                Long n = bases.get(id);
                double total = p.root.value();
                if (n == null) profileOnly++;
                if (total == 0) zero++;
                if (total < 50) lowCoverage++;
                if (n != null && n < 1_000_000_000L) lowBases++;
                boolean keep = n != null && total >= 50 && n >= 1_000_000_000L;
                if (keep) {
                    retained++;
                    root.add(total);
                    species.add(p.species.value());
                    annotations.add(p.annotation());
                }
                writer.write(id + "\t" + total + "\t" + p.species.value() + "\t"
                        + (total == 0 ? "NA\tNA" : p.annotation() + "\t" + p.rounded / SCALE)
                        + "\t" + (n == null ? "NA" : n) + "\t" + keep + "\n");
            }
            for (var entry : bases.entrySet()) {
                if (!profiles.containsKey(entry.getKey())) {
                    metadataOnly++;
                    writer.write(entry.getKey() + "\tNA\tNA\tNA\tNA\t" + entry.getValue() + "\tfalse\n");
                }
            }
        }
        Files.writeString(out.resolve("summary.tsv"), "metric\tvalue\ninput_rows\t" + rows
                + "\nspecies_rows\t" + speciesRows + "\nempty_species_rows\t" + empty
                + "\nprofile_samples\t" + profiles.size() + "\nmetadata_samples\t" + bases.size()
                + "\nprofile_only\t" + profileOnly + "\nmetadata_only\t" + metadataOnly
                + "\nzero_coverage\t" + zero + "\nbelow_coverage\t" + lowCoverage + "\nbelow_bases\t" + lowBases
                + "\nretained_samples\t" + retained + "\npooled_percent\t"
                + (retained == 0 ? "NA" : 100 * (species.value() / root.value()))
                + "\naverage_percent\t" + (retained == 0 ? "NA" : annotations.value() / retained)
                + "\n", StandardOpenOption.CREATE_NEW);
        if (profileOnly + metadataOnly > 0)
            warnings.add(profileOnly + " profile-only and " + metadataOnly + " metadata-only samples skipped. "
                    + "Check flat_name in fractions.tsv. Names are compared exactly, including any _R suffix.");
        if (empty > 0) warnings.add(empty + " rows have an empty s__ annotation. The study's literal rule includes them.");
        if (zero > 0) warnings.add(zero + " zero-coverage profiles have undefined percentages (NA).");
        if (lowCoverage + lowBases > 0) warnings.add("Filters flagged " + lowCoverage + " profiles below coverage 50 and "
                + lowBases + " matched samples below 1 Gbp. Counts can overlap.");
        if (retained == 0) warnings.add("NO_RESULT. Check sample identifiers, absolute coverage and total bases. "
                + "No matched sample passed both study filters.");
        return retained;
    }
}
