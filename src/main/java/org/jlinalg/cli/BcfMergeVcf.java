/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.Path;
import java.util.*;
import java.util.regex.Pattern;

/** One sorted GT projection or sites-only rsID stream. */
final class BcfMergeVcf implements AutoCloseable {
    record Key(int rank, int pos) implements Comparable<Key> {
        public int compareTo(Key k) {
            return rank != k.rank ? Integer.compare(rank, k.rank) : Integer.compare(pos, k.pos);
        }
    }
    record Row(Key key, String chrom, String id, String ref, List<String> alts,
               String qual, String filter, List<String> calls) {}

    private static final String COLUMNS = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO";
    private static final Pattern CONTIG = Pattern.compile("##contig=<ID=([A-Za-z0-9_.-]+)(,.*)?>");
    private static final Pattern LENGTH = Pattern.compile(",length=([0-9]+)(?=,|>)");
    private static final Pattern DNA = Pattern.compile("[ACGT]+");
    private static final Pattern GT = Pattern.compile("(?:\\.|0|[1-9][0-9]*)(?:[/|](?:\\.|0|[1-9][0-9]*))?");
    private static final Pattern QUAL = Pattern.compile("(?:[0-9]+(?:\\.[0-9]*)?|\\.[0-9]+)(?:[eE][-+]?[0-9]+)?");
    private static final Pattern NAME = Pattern.compile("[^\\s;,=<>]+");
    private static final Pattern RS = Pattern.compile("rs[0-9]+(?:;rs[0-9]+)*");
    private final BufferedReader in;
    private final boolean annotation;
    final Set<String> contigs = new LinkedHashSet<>();
    final List<String> samples = new ArrayList<>();
    long records, projected, line;
    Row row;

    BcfMergeVcf(Path path, boolean annotation, Map<String,Integer> lengths, String build) throws IOException {
        this.annotation = annotation;
        in = FollowupSupport.textReader(path);
        try { header(lengths, build); }
        catch (IOException | RuntimeException e) { in.close(); throw e; }
    }

    private IOException bad(String reason) {
        return new IOException((annotation ? "Annotation" : "Cohort") + " VCF line " + line + ". " + reason);
    }

    private void header(Map<String,Integer> lengths, String build) throws IOException {
        String s;
        while ((s = in.readLine()) != null) {
            line++;
            if (line == 1 && !s.matches("##fileformat=VCFv4\\.[0-5]"))
                throw bad("Supply VCF 4 text. Use the upstream engine for BCF.");
            if (s.startsWith("##contig=")) {
                var m = CONTIG.matcher(s);
                if (!m.matches() || !contigs.add(m.group(1))) throw bad("Invalid or duplicate contig declaration.");
                var len = LENGTH.matcher(s);
                if (len.find()) {
                    int value = Integer.parseInt(len.group(1));
                    Integer prior = lengths.putIfAbsent(m.group(1), value);
                    if (value <= 0 || prior != null && prior != value) throw bad("Conflicting contig lengths.");
                }
            }
            if (s.startsWith("##reference=") || s.startsWith("##contig=")) {
                String folded = s.toLowerCase(Locale.ROOT);
                boolean v37 = folded.contains("grch37") || folded.contains("hg19");
                boolean v38 = folded.contains("grch38") || folded.contains("hg38");
                if (v37 && !build.equals("GRCh37") || v38 && !build.equals("GRCh38"))
                    throw bad("Header disagrees with --build. Check all references before merging.");
            }
            if (s.startsWith("##")) continue;
            if (contigs.isEmpty()) throw bad("Declare sorted ##contig lines in every input.");
            if (annotation && s.equals(COLUMNS)) return;
            if (!annotation && s.startsWith(COLUMNS + "\tFORMAT\t")) {
                for (String name : s.substring(COLUMNS.length()+8).split("\t", -1)) {
                    if (!NAME.matcher(name).matches() || name.equals(".")) throw bad("Invalid sample ID.");
                    samples.add(name);
                }
                return;
            }
            throw bad(annotation ? "Supply a sites-only dbSNP VCF." : "Check #CHROM header and sample columns.");
        }
        throw bad("Missing #CHROM header.");
    }

    // Topological order permits chromosome subsets without lexical sorting of chromosome numbers.
    static Map<String,Integer> ranks(List<BcfMergeVcf> inputs) throws IOException {
        var edges = new LinkedHashMap<String,Set<String>>();
        var indegree = new LinkedHashMap<String,Integer>();
        for (var in : inputs) {
            String prev = null;
            for (String c : in.contigs) {
                edges.computeIfAbsent(c, k -> new LinkedHashSet<>());
                indegree.putIfAbsent(c, 0);
                if (prev != null && edges.get(prev).add(c)) indegree.merge(c, 1, Integer::sum);
                prev = c;
            }
        }
        var ready = new ArrayDeque<String>();
        indegree.forEach((c,n) -> { if (n == 0) ready.add(c); });
        var rank = new LinkedHashMap<String,Integer>();
        while (!ready.isEmpty()) {
            String c = ready.remove();
            rank.put(c, rank.size());
            for (String next : edges.get(c)) if (indegree.merge(next, -1, Integer::sum) == 0) ready.add(next);
        }
        if (rank.size() != edges.size()) throw new IOException("Inconsistent contig order. Sort against one dictionary.");
        return rank;
    }

    void advance(Map<String,Integer> rank, Map<String,Integer> lengths) throws IOException {
        String lineText = in.readLine();
        if (lineText == null) { row = null; return; }
        records++;
        line++;
        String[] f = lineText.split("\t", -1);
        if (f.length != (annotation ? 8 : 9+samples.size()) || !contigs.contains(f[0]))
            throw bad("Wrong column count or undeclared contig.");
        int pos = Integer.parseInt(f[1]);
        var key = new Key(rank.get(f[0]), pos);
        if (row != null && key.compareTo(row.key()) < (annotation ? 0 : 1))
            throw bad("Unsorted or duplicate coordinate. Normalize and combine split cohort records first.");
        String ref = f[3];
        List<String> alts = List.of(f[4].split(",", -1));
        long end = pos + (long)ref.length() - 1;
        if (pos < 1 || end > lengths.getOrDefault(f[0], Integer.MAX_VALUE) || end > (1L<<29))
            throw bad("Invalid position or outside TBI range.");
        if (!DNA.matcher(ref).matches() || new HashSet<>(alts).size() != alts.size())
            throw bad("Expected uppercase DNA and distinct alternate alleles.");
        for (String alt : alts) {
            if (ref.equals(alt) || !DNA.matcher(alt).matches())
                throw bad("Supply literal uppercase A/C/G/T alleles.");
            if (!annotation && !simple(ref,alt)) throw bad("Use normalized SNVs and simple indels or choose upstream.");
        }
        if (annotation) {
            if (!RS.matcher(f[2]).matches()) throw bad("Expected rs identifiers.");
        } else {
            for (String id : f[2].split(";", -1)) if (!NAME.matcher(id).matches() || id.equals(".") && !f[2].equals("."))
                throw bad("Invalid ID.");
            if (!f[5].equals(".") && (!QUAL.matcher(f[5]).matches() || !Double.isFinite(Double.parseDouble(f[5]))))
                throw bad("Invalid QUAL.");
            if (!f[6].equals(".") && !f[6].equals("PASS")) throw bad("Prefilter failed sites or use upstream to preserve FILTER.");
        }
        var calls = new ArrayList<String>(samples.size());
        if (!annotation) {
            var fmt = List.of(f[8].split(":", -1));
            if (!fmt.get(0).equals("GT") || fmt.contains("") || new HashSet<>(fmt).size() != fmt.size())
                throw bad("FORMAT must start with GT and have unique keys.");
            if (fmt.size() > 1 || !f[7].equals(".")) projected++;
            for (int i=9; i<f.length; i++) {
                int colon = f[i].indexOf(':');
                String gt = colon < 0 ? f[i] : f[i].substring(0, colon);
                if (!GT.matcher(gt).matches() || colon >= 0 && f[i].chars().filter(c -> c == ':').count() >= fmt.size())
                    throw bad("Invalid GT or FORMAT. Require one or two alleles.");
                int sep = separator(gt);
                check(gt, 0, sep < 0 ? gt.length() : sep, alts.size());
                if (sep >= 0) check(gt, sep+1, gt.length(), alts.size());
                calls.add(gt);
            }
        }
        row = new Row(key, f[0], f[2], ref, alts, f[5], f[6], calls);
    }

    private static boolean simple(String ref, String alt) {
        return ref.length() == 1 && alt.length() == 1 ||
                (Math.min(ref.length(), alt.length()) == 1 && ref.charAt(0) == alt.charAt(0));
    }
    static int separator(String gt) { return Math.max(gt.indexOf('/'), gt.indexOf('|')); }
    private void check(String gt, int from, int to, int max) throws IOException {
        if (gt.charAt(from) != '.' && Integer.parseInt(gt, from, to, 10) > max) throw bad("GT allele out of range.");
    }
    public void close() throws IOException { in.close(); }
}
