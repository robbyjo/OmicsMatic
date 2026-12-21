/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import java.util.regex.Pattern;

/** SMTpred read_files at 563ba907aaf2, with explicit checks for unsafe positional matches. */
final class SmtInputs {
    private static final Pattern SPACE = Pattern.compile("\\s+");
    private static final Pattern NUMBER = Pattern.compile("[+-]?(?:[0-9]+\\.?[0-9]*|\\.[0-9]+)(?:[eE][+-]?[0-9]+)?");
    private static final String GENOTYPE = "fid iid score_sum score_average input_variants observed_variants "
            + "imputed_variants observed_alleles denominator_alleles status";

    private SmtInputs() {}

    /** Identifiers contain the two output fields separated by a tab. Values are trait by row. */
    record Data(List<String> ids, double[][] values) {}

    private record Columns(int id, int a1, int a2, int value) {
        static Columns beta(String[] names, Path path) throws IOException {
            var indices = new HashMap<String,Integer>();
            for (int i = 0; i < names.length; i++) {
                String name = names[i].toLowerCase(Locale.ROOT);
                String key = switch (name) {
                    case "snp", "snpid", "rs", "rsid" -> "snp";
                    case "beta", "b" -> "beta";
                    default -> name;
                };
                if (indices.put(key, i) != null)
                    throw new IOException("Duplicate or ambiguous SMTpred column " + name + " in " + path);
            }
            if (!indices.keySet().containsAll(List.of("snp", "a1", "beta")))
                throw new IOException("Require SNP, A1 and BETA (or b) columns in " + path);
            return new Columns(indices.get("snp"), indices.get("a1"), indices.getOrDefault("a2", -1),
                    indices.get("beta"));
        }

        static Columns profile(String[] names, Path path, List<String> warnings) throws IOException {
            String header = String.join(" ", names);
            return switch (header) {
                case "FID IID PHENO CNT CNT2 SCORE" -> new Columns(0, 1, -1, 5);
                case "FID IID PHENO CNT CNT2 SCORESUM" -> {
                    warnings.add("Using R048 SCORESUM in " + path + ". The original SMTpred parser expects SCORE.");
                    yield new Columns(0, 1, -1, 5);
                }
                case "fid iid score_sum", GENOTYPE -> {
                    warnings.add("Using genotype-score score_sum in " + path
                            + ". Check the scoring and missing-dosage settings for each trait.");
                    yield new Columns(0, 1, -1, 2);
                }
                default -> throw new IOException("Require PLINK FID IID PHENO CNT CNT2 SCORE or SCORESUM, "
                        + "or genotype-score fid iid score_sum in " + path);
            };
        }
    }

    // Retain the first file's index only. Later traits write directly into primitive vectors.
    private static final class Entry {
        final int index;
        final String a2;
        final double first;
        int lastSeen;
        int matches = 1;

        Entry(int index, String a2, double first) {
            this.index = index;
            this.a2 = a2;
            this.first = first;
        }
    }

    static Data read(List<Path> files, boolean profiles, List<String> warnings) throws IOException {
        int traits = files.size();
        if (traits == 0) throw new IOException("Supply at least one SMTpred input file");
        var index = new LinkedHashMap<String,Entry>();
        double[][] values = new double[traits][];
        int[][] order = profiles ? new int[traits][] : null;
        int[] counts = new int[traits];
        Columns first = null;
        for (int t = 0; t < traits; t++) {
            Path path = files.get(t);
            if (t > 0) {
                values[t] = new double[index.size()];
                if (profiles) order[t] = new int[index.size()];
            }
            var unmatched = new HashSet<String>();
            try (var in = FollowupSupport.textReader(path)) {
                String header = in.readLine();
                if (header == null || header.isBlank()) throw new IOException("Missing SMTpred header in " + path);
                String[] names = SPACE.split(header.strip());
                var c = profiles ? Columns.profile(names, path, warnings) : Columns.beta(names, path);
                if (t == 0) first = c;
                else if (!profiles && !c.equals(first))
                    throw new IOException("Incompatible beta columns in " + path
                            + ". Use matching SNP, A1, optional A2 and BETA positions in all files.");
                int line = 1;
                for (String text; (text = in.readLine()) != null;) {
                    line++;
                    if (text.isBlank()) continue;
                    String[] row = SPACE.split(text.strip());
                    if (row.length != names.length)
                        throw invalid(path, line, "Unexpected field count. Check missing values");
                    String id = row[c.id], a1 = row[c.a1], a2 = c.a2 < 0 ? "" : row[c.a2];
                    if (missing(id) || missing(a1) || (c.a2 >= 0 && missing(a2)))
                        throw invalid(path, line, profiles ? "Missing FID or IID" : "Missing SNP or allele");
                    if (!profiles && (a1.equals("0") || a2.equals("0") || a1.equals(a2)))
                        throw invalid(path, line, "Missing or identical alleles");
                    String raw = row[c.value];
                    double value = NUMBER.matcher(raw).matches() ? Double.parseDouble(raw) : Double.NaN;
                    if (!Double.isFinite(value))
                        throw invalid(path, line, profiles ? "Require a finite score" : "Require a finite beta");
                    String key = id + "\t" + a1;
                    counts[t]++;
                    var entry = index.get(key);
                    if (entry == null) {
                        if (t == 0) index.put(key, new Entry(index.size(), a2, value));
                        else if (!unmatched.add(key)) throw duplicate(path, line, profiles);
                        continue;
                    }
                    if (entry.lastSeen == t) throw duplicate(path, line, profiles);
                    entry.lastSeen = t;
                    if (!entry.a2.equals(a2)) continue;
                    entry.matches++;
                    values[t][entry.index] = value;
                    if (profiles) order[t][entry.index] = counts[t];
                }
            }
            if (counts[t] == 0) throw new IOException("No SMTpred data rows in " + path);
        }
        if (!profiles && first.a2 < 0)
            warnings.add("A2 is absent. Only SNP and A1 can be matched. Verify the other allele in all files.");

        var ids = new ArrayList<String>(index.size());
        int[] previous = new int[traits];
        values[0] = new double[index.size()];
        for (var item : index.entrySet()) {
            var entry = item.getValue();
            if (entry.matches != traits) continue;
            int out = ids.size();
            ids.add(item.getKey());
            values[0][out] = entry.first;
            for (int t = 1; t < traits; t++) {
                // The source filters each profile in its own order before combining by position.
                // Check this only on the final intersection, after all traits have been read.
                if (profiles) {
                    int current = order[t][entry.index];
                    if (current <= previous[t])
                        throw new IOException("FID/IID order differs in " + files.get(t)
                                + ". Sort the shared people in the same order in all profiles before combining.");
                    previous[t] = current;
                }
                values[t][out] = values[t][entry.index];
            }
        }
        for (int t = 0; t < traits; t++) {
            if (counts[t] != ids.size())
                warnings.add("Omitted " + (counts[t] - ids.size()) + " of " + counts[t] + " rows in " + files.get(t)
                        + (profiles ? ". Check FID/IID overlap across all profiles."
                                    : ". Check SNP and allele matches across all traits. No allele flips were applied."));
            if (ids.size() != index.size()) values[t] = Arrays.copyOf(values[t], ids.size());
        }
        if (ids.isEmpty()) throw new IOException(profiles ? "No shared FID/IID pairs" : "No shared SNP and allele pairs");
        return new Data(ids, values);
    }

    private static boolean missing(String value) {
        return value.equals(".") || value.equalsIgnoreCase("NA") || value.equalsIgnoreCase("NaN");
    }

    private static IOException invalid(Path path, int line, String issue) {
        return new IOException(issue + " in " + path + " at line " + line);
    }

    private static IOException duplicate(Path path, int line, boolean profiles) {
        return invalid(path, line, profiles ? "Duplicate FID/IID pair" : "Duplicate SNP/A1 pair");
    }
}
