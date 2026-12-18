/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.FollowupSupport.textReader;

/** Shared-target ranking for the single-sample mode of Bin Chicken 0.9.6. */
final class BinchickenNeighbors {
    record Sample(String name, long size) {}
    record Key(String gene, String feature) {}
    record Row(int id, int targets, long size, String name) {}
    record Neighbor(int id, int shared, String name) {}

    // Match UTF-8 lexical order even for supplementary code points.
    private static final Comparator<String> ORDER = (a,b) -> {
        int i = 0;
        while (i < a.length() && i < b.length()) {
            int first = a.codePointAt(i), second = b.codePointAt(i);
            if (first != second) return Integer.compare(first, second);
            i += Character.charCount(first);
        }
        return Integer.compare(a.length(), b.length());
    };
    private static final Comparator<Neighbor> BEST = Comparator.comparingInt(Neighbor::shared)
            .reversed().thenComparing(Neighbor::name, ORDER);

    /** Each target starts as a singleton. Retain duplicate rows until applying the pair test. */
    private static final class Target {
        final int first;
        final double initial;
        int count = 1;
        int[] ids;
        double[] coverage;
        double peak;

        Target(int sample, double value) {
            first = sample;
            initial = peak = value;
        }
        void add(int sample, double value) {
            if (count == 1) {
                ids = new int[4];
                coverage = new double[4];
                ids[0] = first;
                coverage[0] = initial;
            } else if (count == ids.length) {
                ids = Arrays.copyOf(ids, Math.multiplyExact(count, 2));
                coverage = Arrays.copyOf(coverage, ids.length);
            }
            ids[count] = sample;
            coverage[count++] = value;
            peak = Math.max(peak, value);
        }

        // Only edges whose two row coverages sum strictly above the threshold qualify.
        // Every qualifying endpoint pairs with a maximum in another sample. If the
        // maximum is confined to one sample, it too needs a second distinct endpoint.
        int[] members(double threshold, int[] seen, int stamp) {
            if (count == 1) return null;
            int used = 0;
            for (int i = 0; i < count; i++) {
                int id = ids[i];
                if (seen[id] != stamp && coverage[i] + peak > threshold) {
                    ids[used++] = id;
                    seen[id] = stamp;
                }
            }
            return used > 1 ? Arrays.copyOf(ids, used) : null;
        }
    }

    private final List<Sample> samples = new ArrayList<>();
    private final Map<String,Integer> index = new HashMap<>();
    private final List<List<int[]>> memberships = new ArrayList<>();
    private final int[] scores;
    private final int[] touched;
    private final List<String> warnings;
    private long rows, unmatched, renamed;
    private int distinct, retained, cutoffTies;

    BinchickenNeighbors(Path sizes, List<String> warnings) throws IOException {
        this.warnings = warnings;
        try (var reader = textReader(sizes)) {
            int line = 0;
            for (String row; (row = reader.readLine()) != null;) {
                line++;
                String[] f = row.split(",", -1);
                if (f.length != 2 || f[0].isBlank() || !f[0].equals(f[0].strip())
                        || f[0].chars().anyMatch(Character::isISOControl) || !f[1].matches("[0-9]+"))
                    throw new IOException("Expected sample,read_size without a header at line " + line);
                if (index.putIfAbsent(f[0], samples.size()) != null)
                    throw new IOException("Duplicate sample " + f[0]);
                samples.add(new Sample(f[0], Long.parseLong(f[1])));
                memberships.add(new ArrayList<>());
            }
        }
        if (samples.isEmpty()) throw new IOException("Provide a nonempty sample size file");
        scores = new int[samples.size()];
        touched = new int[samples.size()];
    }

    private Set<Integer> focus(Path list) throws IOException {
        if (list == null) return new HashSet<>(index.values());
        var ids = new HashSet<Integer>();
        try (var reader = textReader(list)) {
            for (String line; (line = reader.readLine()) != null;) {
                Integer id = index.get(line);
                if (id == null || !ids.add(id)) throw new IOException("Unknown or duplicate focal sample " + line);
            }
        }
        if (ids.isEmpty()) throw new IOException("Empty focal sample list");
        return ids;
    }

    private void buildIndex(Path input, int minimum) throws IOException {
        var targets = new HashMap<Key,Target>();
        try (var reader = textReader(input)) {
            String header = reader.readLine();
            if (header == null) throw new IOException("Missing profile table header");
            var names = Arrays.asList(header.split("\t", -1));
            if (new HashSet<>(names).size() != names.size() || !names.containsAll(
                    List.of("gene","sample","sequence","num_hits","coverage","taxonomy","found_in")))
                throw new IOException("Use the unbinned OTU table header. See binchicken --help");
            int sample = names.indexOf("sample"), gene = names.indexOf("gene");
            int feature = names.indexOf("sequence"), depth = names.indexOf("coverage");
            for (String row; (row = reader.readLine()) != null;) {
                rows++;
                String[] f = row.split("\t", -1);
                if (f.length != names.size() || f[sample].isBlank() || f[gene].isBlank() || f[feature].isBlank())
                    throw new IOException("Invalid profile fields on line " + (rows + 1));
                double value;
                try { value = Double.parseDouble(f[depth]); }
                catch (NumberFormatException e) { throw new IOException("Invalid coverage on line " + (rows + 1)); }
                if (!Double.isFinite(value) || value < 0) throw new IOException("Invalid coverage on line " + (rows + 1));
                Integer id = index.get(f[sample]);
                if (id == null) {
                    id = index.get(f[sample].replaceFirst("[_.]R?1$", ""));
                    if (id == null) { unmatched++; continue; }
                    renamed++;
                }
                var key = new Key(f[gene], f[feature]);
                var target = targets.get(key);
                if (target == null) targets.put(key, new Target(id, value));
                else target.add(id, value);
            }
        }
        if (unmatched > 0) warnings.add(unmatched + " unmatched profile rows excluded. Check sample identifiers.");
        if (renamed > 0) warnings.add(renamed + " rows matched after read suffix removal. Verify the sample names.");
        int[] seen = new int[samples.size()];
        for (var target : targets.values()) {
            int[] group = target.members(minimum, seen, ++distinct);
            if (group != null) {
                retained++;
                for (int id : group) memberships.get(id).add(group);
            }
        }
    }

    private String rank(Row row, int limit, Writer matches, Writer ties) throws IOException {
        // A target retained via a third sample counts even without a direct qualifying pair.
        int length = 0;
        for (int[] members : memberships.get(row.id))
            for (int id : members)
                if (id != row.id && scores[id]++ == 0) touched[length++] = id;
        var best = new PriorityQueue<Neighbor>(BEST.reversed());
        for (int i = 0; i < length && limit > 1; i++) {
            int id = touched[i];
            var candidate = new Neighbor(id, scores[id], samples.get(id).name);
            if (best.size() < limit - 1) best.add(candidate);
            else if (BEST.compare(candidate, best.element()) < 0) {
                best.remove();
                best.add(candidate);
            }
        }
        var selected = new ArrayList<>(best);
        selected.sort(BEST);
        int cutoff = best.isEmpty() ? 0 : best.element().shared;
        var chosen = new ArrayList<String>();
        chosen.add(row.name);
        var picked = new HashSet<Integer>();
        for (var n : selected) {
            chosen.add(n.name);
            picked.add(n.id);
            matches.write(row.name + "\t" + n.name + "\t" + n.shared + "\n");
        }
        int excluded = 0;
        for (int i = 0; i < length; i++) {
            int id = touched[i];
            if (scores[id] == cutoff && !picked.contains(id)) excluded++;
        }
        if (excluded > 0) {
            cutoffTies++;
            var tied = new ArrayList<Integer>();
            for (int i = 0; i < length; i++) if (scores[touched[i]] == cutoff) tied.add(touched[i]);
            tied.sort(Comparator.comparing(id -> samples.get(id).name, ORDER));
            for (int id : tied)
                ties.write(row.name + "\t" + samples.get(id).name + "\t" + cutoff + "\t" + picked.contains(id) + "\n");
        }
        for (int i = 0; i < length; i++) scores[touched[i]] = 0;
        chosen.sort(ORDER);
        return String.join(",", chosen);
    }

    void write(Path input, Path subset, Path out, int minimum, int limit) throws IOException {
        var focal = focus(subset);
        buildIndex(input, minimum);
        var results = new ArrayList<Row>();
        for (int id : focal) {
            var s = samples.get(id);
            if (!memberships.get(id).isEmpty())
                results.add(new Row(id, memberships.get(id).size(), s.size, s.name));
        }
        results.sort(Comparator.comparingInt(Row::targets).reversed().thenComparingLong(Row::size)
                .thenComparing(Row::name, ORDER));
        try (var clusters = Files.newBufferedWriter(out.resolve("elusive_clusters.tsv"));
             var matches = Files.newBufferedWriter(out.resolve("matches.tsv"));
             var ties = Files.newBufferedWriter(out.resolve("ties.tsv"))) {
            clusters.write("samples\tlength\ttotal_targets\ttotal_size\trecover_samples\tcoassembly\n");
            matches.write("sample\tneighbor\tshared_targets\n");
            ties.write("sample\tcandidate\tshared_targets\tselected\n");
            int number = 0;
            for (var row : results) {
                String names = rank(row, limit, matches, ties);
                clusters.write(row.name + "\t1\t" + row.targets + "\t" + row.size + "\t" + names
                        + "\tcoassembly_" + number++ + "\n");
            }
        }
        if (cutoffTies > 0) warnings.add(cutoffTies + " samples have a cutoff tie. Java selects by name. "
                + "Review ties.tsv before comparing membership with upstream.");
        if (focal.size() > results.size()) warnings.add((focal.size() - results.size())
                + " focal samples lack qualifying pairs. Check the input table, names and coverage threshold.");
        Files.writeString(out.resolve("summary.tsv"), "metric\tvalue\nsamples\t" + samples.size()
                + "\nfocal_samples\t" + focal.size() + "\nprofile_rows\t" + rows
                + "\nunmatched_rows\t" + unmatched + "\nsuffix_matches\t" + renamed
                + "\ndistinct_targets\t" + distinct + "\nretained_targets\t" + retained
                + "\nclusters\t" + results.size() + "\ncutoff_ties\t" + cutoffTies + "\n");
    }
}
