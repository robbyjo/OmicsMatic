/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedReader;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.NoSuchFileException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Comparator;
import java.util.HashMap;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.regex.Pattern;

/** Souporcell 2.5 shared_samples.py candidate ranking across two completed experiments. */
final class SouporcellMatch {
    private static final Pattern SPACE = Pattern.compile("\\s+");
    static final String MERGED = "souporcell_merged_sorted_vcf.vcf.gz";
    static final String COMMON = "common_variants_covered.vcf";
    static final String SOURCE_COMMIT = "12f2cfd5c6ddb97eb4fecbcd8e00340b2fe5b37e";

    record Pair(int first, int second, double loss) {}
    record Result(int matches, int covered, int firstSinglets, int secondSinglets, int firstClusters, int secondClusters,
                  List<Pair> candidates, List<String> warnings) {}
    private record Variant(String chromosome, String position, String fourth, String alt, int row) {}
    private record Loci(Map<Integer, Integer> first, Map<Integer, Integer> second) {}
    private record Experiment(int singlets, Map<Integer, Counts> groups) {}
    private record Entry(int locus, int cell, long count) {}

    private SouporcellMatch() {}

    static String vcfName(Path first) throws IOException {
        if (Files.isRegularFile(first.resolve(MERGED))) return MERGED;
        if (Files.isRegularFile(first.resolve(COMMON))) return COMMON;
        throw new NoSuchFileException("Supply the original run directory containing " + MERGED + " or " + COMMON + ": " + first);
    }

    static Result match(Path first, Path second, String vcfName, int shared) throws IOException {
        var warnings = new ArrayList<String>();
        Loci loci = intersect(first.resolve(vcfName), second.resolve(vcfName), warnings);
        Experiment a = experiment(first, loci.first, warnings);
        Experiment b = experiment(second, loci.second, warnings);
        if (!a.groups.containsKey(0)) {
            throw new IOException("No first-experiment singlet assigned to cluster 0 has a paired matrix entry at a matched locus. "
                    + "The original program requires that cluster. Check VCF identity, matrix order and cluster calls.");
        }
        int[] covered = new int[loci.first.size()];
        int size = 0;
        for (int index = 0; index < covered.length; index++) {
            if (covered(a, index) && covered(b, index)) covered[size++] = index;
        }
        if (size == 0) warnings.add("No matched locus had eight or more reads in every observed cluster in both experiments. "
                + "All reported losses are zero and carry no donor-identification information. Check sequencing coverage.");
        if (b.groups.isEmpty()) warnings.add("No second-experiment cluster had a singlet count record at a matched locus. "
                + "Check the second clusters.tsv and matrix ordering before using this header-only output.");
        if (shared <= 0) warnings.add("The requested shared count is nonpositive. The original returns no candidate rows. "
                + "Supply a positive expected donor overlap to inspect candidates.");
        var pairs = new ArrayList<Pair>();
        for (var x : a.groups.entrySet()) {
            for (var y : b.groups.entrySet()) {
                double loss = 0;
                for (int i = 0; i < size; i++) {
                    int index = covered[i];
                    double delta = x.getValue().referenceFraction(index) - y.getValue().referenceFraction(index);
                    loss += delta * delta;
                }
                pairs.add(new Pair(x.getKey(), y.getKey(), loss));
            }
        }
        pairs.sort(Comparator.comparingDouble(Pair::loss)); // Stable: original dictionary insertion order breaks ties.
        int n = (int) Math.min(pairs.size(), Math.max(0L, 2L * shared));
        for (int i = 1; i < pairs.size() && i <= n; i++) {
            if (pairs.get(i - 1).loss == pairs.get(i).loss) {
                warnings.add("Candidate losses tie in or at the reported tail. Upstream preserves cluster encounter order. "
                        + "Use external donor evidence to resolve ambiguous candidates.");
                break;
            }
        }
        return new Result(loci.first.size(), size, a.singlets, b.singlets, a.groups.size(), b.groups.size(),
                List.copyOf(pairs.subList(0, n)), List.copyOf(warnings));
    }

    private static boolean covered(Experiment experiment, int locus) {
        for (Counts counts : experiment.groups.values()) if (counts.depth[locus] < 8) return false;
        return true;
    }

    private static final class Counts {
        private final long[] ref;
        private final long[] depth;
        Counts(int loci) { ref = new long[loci]; depth = new long[loci]; }
        void add(int site, long reference, long alternate) {
            ref[site] = Math.addExact(ref[site], reference);
            depth[site] = Math.addExact(depth[site], Math.addExact(reference, alternate));
        }
        double referenceFraction(int site) { return (double) ref[site] / depth[site]; }
    }

    private static final class Variants {
        private final BufferedReader reader;
        private final Path path;
        private int row;

        Variants(BufferedReader reader, Path path) { this.reader = reader; this.path = path; }
        Variant next() throws IOException {
            String line = reader.readLine();
            if (row == 0) {
                while (line != null && line.startsWith("#")) line = reader.readLine();
            }
            if (line == null) return null;
            String[] fields = SPACE.split(line.strip(), 6);
            if (fields.length < 4) throw new IOException("Malformed locus record " + (row + 1) + " in " + path);
            return new Variant(fields[0], fields[1], fields[3], fields.length > 4 ? fields[4] : null, ++row);
        }
    }

    private static Loci intersect(Path first, Path second, List<String> warnings) throws IOException {
        var a = new HashMap<Integer,Integer>();
        var b = new HashMap<Integer,Integer>();
        int alternateDifferences = 0;
        try (var rf = VisiumInputs.reader(first); var rs = VisiumInputs.reader(second)) {
            var f = new Variants(rf, first);
            var s = new Variants(rs, second);
            Variant x = f.next(), y = s.next();
            if (x == null || y == null) throw new IOException("Both locus files must contain at least one data row.");
            if (!x.chromosome.equals(y.chromosome)) throw new IOException("VCFs start on different chromosomes. "
                    + "Check both reference assemblies and original locus order.");
            String previousX = x.chromosome, previousY = y.chromosome;
            while (x != null && y != null) {
                String cx = x.chromosome, cy = y.chromosome;
                if (cx.equals(cy)) {
                    int order = x.position.compareTo(y.position); // Source compares POS strings, including their spelling.
                    if (order == 0 && x.fourth.equals(y.fourth)) {
                        a.put(x.row, a.size());
                        b.put(y.row, b.size());
                        if (x.alt != null && y.alt != null && !x.alt.equals(y.alt)) alternateDifferences++;
                    }
                    if (order <= 0) x = f.next();
                    if (order >= 0 && x != null) y = s.next();
                } else if (!cx.equals(previousX)) {
                    while (y != null && !y.chromosome.equals(cx)) y = s.next();
                    if (y != null) cy = y.chromosome;
                } else if (!cy.equals(previousY)) {
                    while (x != null && !x.chromosome.equals(cy)) x = f.next();
                    if (x != null) cx = x.chromosome;
                } else {
                    throw new IOException("VCF chromosome traversal stalled. Check reference and chromosome ordering.");
                }
                previousX = cx;
                previousY = cy;
            }
        }
        if (alternateDifferences > 0) warnings.add(alternateDifferences + " matched locus rows have different VCF ALT fields. "
                + "The original checks column 4 (REF) only. Verify allele compatibility independently before assigning donors.");
        return new Loci(a,b);
    }

    private static Experiment experiment(Path run, Map<Integer,Integer> loci, List<String> warnings) throws IOException {
        var singlets = new HashMap<Integer,Integer>();
        try (var reader = VisiumInputs.reader(run.resolve("clusters.tsv"))) {
            if (reader.readLine() == null) throw new IOException("Missing clusters.tsv header in " + run);
            String row;
            int cell = 0;
            while ((row = reader.readLine()) != null) {
                cell++;
                String[] fields = SPACE.split(row.strip(), 4);
                if (fields.length < 2) throw new IOException("Missing cell status on clusters.tsv row " + cell + " in " + run);
                if ("singlet".equals(fields[1])) {
                    if (fields.length < 3) throw new IOException("Missing singlet cluster on row " + cell + " in " + run);
                    singlets.put(cell, Integer.parseInt(fields[2]));
                }
            }
        }
        var groups = new LinkedHashMap<Integer,Counts>();
        try (var refs = VisiumInputs.reader(run.resolve("ref.mtx")); var alts = VisiumInputs.reader(run.resolve("alt.mtx"))) {
            for (int i = 0; i < 3; i++) {
                if (refs.readLine() == null || alts.readLine() == null) throw new IOException("Expected original three-line Matrix Market headers in " + run);
            }
            while (true) {
                String ref = refs.readLine(), alt = alts.readLine();
                if (ref == null || alt == null) {
                    if (ref != null || alt != null) warnings.add("The ref.mtx and alt.mtx files have different record counts in " + run
                            + ". The original stops at the shorter file. Verify the paired matrices before interpreting candidates.");
                    break;
                }
                Entry r = entry(ref), t = entry(alt);
                if (r.locus != t.locus || r.cell != t.cell) throw new IOException("REF and ALT matrix coordinates disagree in " + run
                        + ". Supply the paired original matrices in identical record order.");
                Integer site = loci.get(r.locus), label = singlets.get(r.cell);
                if (site != null && label != null) groups.computeIfAbsent(label, k -> new Counts(loci.size())).add(site,r.count,t.count);
            }
        }
        return new Experiment(singlets.size(), groups);
    }

    private static Entry entry(String line) throws IOException {
        String[] fields = SPACE.split(line.strip());
        if (fields.length != 3) throw new IOException("Expected exactly three fields in each paired Matrix Market coordinate record.");
        int locus = Integer.parseInt(fields[0]), cell = Integer.parseInt(fields[1]);
        long count = Long.parseLong(fields[2]);
        if (locus < 1 || cell < 1 || count < 0) throw new IOException("Use one-based matrix coordinates and nonnegative allele counts.");
        return new Entry(locus,cell,count);
    }
}
