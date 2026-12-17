/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.math.BigDecimal;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import java.util.regex.Pattern;

import org.apache.commons.csv.CSVRecord;
import static org.jlinalg.cli.AnalysisFileSupport.*;

/** Parsimony and volume-adjusted sums on identified, corrected numeric evidence. */
final class ProteinInferenceCli {
    private ProteinInferenceCli() {}

    static final String HELP = """
            protein-inference ratios --input TSV --out NEW
              Audit released fold changes using row_id, fold_change, reported_log2.
            protein-inference group --input TSV --out NEW
              Columns sample, peptide, proteins (semicolon-separated IDs), precursor, precursor_q,
              fragment, area. Use opaque IDs and corrected, normalized linear fragment areas.
              First review groups.tsv for inferred group IDs (sorted, joined by semicolons).
            protein-inference quantify --input TSV --design TSV --protein-q TSV --shared unique|razor --out NEW
              Design columns sample, volume_factor. Supply sample, protein_group, q for each
              selected group with evidence in a sample. Use NA explicitly for unknown q.
              Both q cutoffs are inclusive at 0.01. Shared peptides after parsimony are
              excluded (unique) or assigned to the best-supported group (razor, ties excluded).
              Inspect assignments.tsv, quantities.tsv and WARNINGS.md before using protein-groups.tsv.
              No raw spectra, q estimation, proprietary runtime or relative abundance normalization.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args[0].equals("help") || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            boolean quantify = args[0].equals("quantify");
            if (!quantify && !Set.of("group","ratios").contains(args[0])) throw new IllegalArgumentException("Use group, ratios or quantify");
            var opts = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length), quantify
                    ? Set.of("input","design","protein-q","shared","out") : Set.of("input","out"));
            return VariantScoreAnalysis.execute("protein-inference", args[0], opts, out, err,
                    (dir, meta, warnings) -> {
                        if (args[0].equals("ratios")) ratios(opts,dir,meta,warnings);
                        else compute(opts, quantify, dir, meta, warnings);
                    });
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See protein-inference --help.");
            return 2;
        }
    }

    private static final BigDecimal LIMIT = new BigDecimal("0.01");
    private static final Pattern ID = Pattern.compile("[a-zA-Z0-9_][a-zA-Z0-9_.:|+/-]*");

    private static String id(String text) throws IOException {
        if (text.equals("NA") || !ID.matcher(text).matches())
            throw new IOException("Use nonmissing opaque identifiers without whitespace or delimiters");
        return text;
    }

    private static SortedSet<String> members(String text) throws IOException {
        var ids = new TreeSet<String>();
        for (String part : text.split(";", -1))
            if (!ids.add(id(part))) throw new IOException("Repeated protein in the same membership list");
        return ids;
    }

    private static BigDecimal decimal(CSVRecord row, String name, boolean probability) throws IOException {
        String raw = field(row, name);
        try {
            BigDecimal v = new BigDecimal(raw);
            if (v.signum() < 0 || (probability && v.compareTo(BigDecimal.ONE) > 0)
                    || v.scale() < -308 || v.scale() > 350 || !Double.isFinite(v.doubleValue())
                    || (v.signum() > 0 && v.doubleValue() == 0)) throw new NumberFormatException();
            return v;
        } catch (NumberFormatException ex) {
            throw new IOException("Invalid " + name + " at record " + row.getRecordNumber());
        }
    }

    private record Key(String sample, String name) {}
    private record Peak(BigDecimal q, Set<String> fragments) {}

    private static final class Evidence {
        final SortedSet<String> samples = new TreeSet<>();
        final SortedMap<String,SortedSet<String>> proteins = new TreeMap<>();
        final Map<String,SortedSet<String>> peptides = new TreeMap<>();
        final SortedMap<String,SortedMap<String,BigDecimal>> areas = new TreeMap<>();
        int rejected;

        void read(Pin file) throws IOException {
            var peaks = new HashMap<Key,Peak>();
            var precursorIds = new HashMap<String,String>();
            try (var rows = open(file.path(),"sample","peptide","proteins","precursor","precursor_q","fragment","area")) {
                for (var r : rows) {
                    String sample = id(field(r,"sample")), peptide = id(field(r,"peptide"));
                    String precursor = id(field(r,"precursor")), fragment = id(field(r,"fragment"));
                    var candidates = members(field(r,"proteins"));
                    var q = decimal(r,"precursor_q",true);
                    var area = decimal(r,"area",false);
                    samples.add(sample);
                    var prior = proteins.putIfAbsent(peptide,candidates);
                    if (prior != null && !prior.equals(candidates))
                        throw new IOException("Inconsistent protein membership for " + peptide);
                    String owner = precursorIds.putIfAbsent(precursor,peptide);
                    if (owner != null && !owner.equals(peptide))
                        throw new IOException("Inconsistent peptide identity for precursor " + precursor);
                    var peak = peaks.computeIfAbsent(new Key(sample,precursor), k -> new Peak(q,new HashSet<>()));
                    if (peak.q.compareTo(q) != 0) throw new IOException("Inconsistent precursor q for " + precursor);
                    if (!peak.fragments.add(fragment)) throw new IOException("Duplicate fragment for " + precursor);
                    if (q.compareTo(LIMIT) > 0) {
                        rejected++;
                        continue;
                    }
                    areas.computeIfAbsent(peptide,k -> new TreeMap<>()).merge(sample,area,BigDecimal::add);
                }
            }
            if (areas.isEmpty()) throw new IOException("No precursor passes the 0.01 q cutoff");
            for (String peptide : areas.keySet())
                for (String protein : proteins.get(peptide))
                    peptides.computeIfAbsent(protein,k -> new TreeSet<>()).add(peptide);
        }
    }

    private static final class Group {
        final String name;
        final SortedSet<String> peptides;
        int gain, rank, supportAtSelection;
        boolean tied;
        Group(String name, SortedSet<String> peptides) {
            this.name = name;
            this.peptides = peptides;
            gain = peptides.size();
        }
    }

    // Work on the full experiment. Merge equal peptide neighborhoods before the cover.
    // The priority set contains only groups with uncovered peptides. Mutate a score
    // only when the group is out of the set, updating each edge at most once.
    private static final class Graph {
        final SortedMap<String,Group> groups = new TreeMap<>();
        final SortedMap<String,List<Group>> edges = new TreeMap<>();

        Graph(Evidence evidence) {
            var identical = new HashMap<SortedSet<String>,List<String>>();
            evidence.peptides.forEach((protein,peptides) ->
                    identical.computeIfAbsent(peptides,k -> new ArrayList<>()).add(protein));
            identical.forEach((peptides,names) -> {
                String key = String.join(";",names);
                groups.put(key,new Group(key,peptides));
            });
            var queue = new TreeSet<>(Comparator.<Group>comparingInt(g -> g.gain).reversed().thenComparing(g -> g.name));
            for (var g : groups.values()) {
                queue.add(g);
                for (String p : g.peptides) edges.computeIfAbsent(p,k -> new ArrayList<>()).add(g);
            }
            int rank = 0;
            var covered = new HashSet<String>();
            while (!queue.isEmpty()) {
                var best = queue.pollFirst();
                best.rank = ++rank;
                best.supportAtSelection = best.gain;
                for (String peptide : best.peptides) {
                    if (!covered.add(peptide)) continue;
                    for (var other : edges.get(peptide)) {
                        if (other.rank != 0) continue;
                        if (other.gain == best.gain) best.tied = true;
                        queue.remove(other);
                        if (--other.gain > 0) queue.add(other);
                    }
                }
            }
        }

        void write(Path dir, List<String> warnings) throws IOException {
            int ties = 0;
            try (var w = Files.newBufferedWriter(dir.resolve("groups.tsv"))) {
                w.write("protein_group\tpeptides\tselection_rank\tnew_peptides\toverlap_tie\tstatus\n");
                for (var g : groups.values()) {
                    if (g.tied) ties++;
                    w.write(g.name+"\t"+g.peptides.size()+"\t"+g.rank+"\t"+g.supportAtSelection+"\t"
                            +g.tied+"\t"+(g.rank == 0 ? "COVERED" : "SELECTED")+"\n");
                }
            }
            if (ties > 0) warnings.add(ties+" overlapping greedy ties resolved by sorted group ID. Inspect groups.tsv.");
        }
    }

    private static Map<String,BigDecimal> design(Pin file, Set<String> samples) throws IOException {
        var factors = new LinkedHashMap<String,BigDecimal>();
        try (var rows = open(file.path(),"sample","volume_factor")) {
            for (var r : rows) {
                String sample = id(field(r,"sample"));
                var v = decimal(r,"volume_factor",false);
                if (v.signum() <= 0 || factors.put(sample,v) != null)
                    throw new IOException("Require a single positive volume factor per sample");
            }
        }
        if (!samples.equals(factors.keySet())) throw new IOException("Design must match the evidence samples exactly");
        return factors;
    }

    private static Map<Key,String> confidence(Pin file, Evidence e, Graph graph) throws IOException {
        var qs = new HashMap<Key,String>();
        try (var rows = open(file.path(),"sample","protein_group","q")) {
            for (var r : rows) {
                String sample = id(field(r,"sample"));
                String group = String.join(";",members(field(r,"protein_group")));
                Group g = graph.groups.get(group);
                if (g == null || g.rank == 0 || !e.samples.contains(sample))
                    throw new IOException("Unknown sample or unselected protein group. Check groups.tsv");
                String q = field(r,"q").equals("NA") ? "NA" : decimal(r,"q",true).toPlainString();
                if (qs.put(new Key(sample,group),q) != null) throw new IOException("Duplicate protein group q");
            }
        }
        return qs;
    }

    private static Group choose(List<Group> candidates, boolean razor) {
        if (candidates.size() == 1) return candidates.get(0);
        if (!razor) return null;
        Group best = null;
        int max = 0;
        for (var g : candidates) {
            int size = g.peptides.size();
            if (size > max) {
                best = g;
                max = size;
            } else if (size == max) best = null;
        }
        return best;
    }

    private static Map<Key,BigDecimal> allocate(Path dir, Evidence e, Graph graph, boolean razor,
                                                 Set<Key> observed, List<String> warnings) throws IOException {
        var sums = new HashMap<Key,BigDecimal>();
        int excluded = 0;
        try (var w = Files.newBufferedWriter(dir.resolve("assignments.tsv"))) {
            w.write("sample\tpeptide\tarea\tselected_groups\tprotein_group\tstatus\n");
            for (var edge : graph.edges.entrySet()) {
                var groups = edge.getValue().stream().filter(g -> g.rank > 0).toList();
                var owner = choose(groups,razor);
                String status = groups.size() == 1 ? "UNIQUE" : owner != null ? "RAZOR" : razor ? "TIE" : "SHARED";
                String candidates = String.join(",",groups.stream().map(g -> g.name).toList());
                if (owner == null) excluded++;
                for (var a : e.areas.get(edge.getKey()).entrySet()) {
                    for (var g : groups) observed.add(new Key(a.getKey(),g.name));
                    if (owner != null) sums.merge(new Key(a.getKey(),owner.name),a.getValue(),BigDecimal::add);
                    w.write(a.getKey()+"\t"+edge.getKey()+"\t"+a.getValue().toPlainString()+"\t"+candidates
                            +"\t"+(owner == null ? "NA" : owner.name)+"\t"+status+"\n");
                }
            }
        }
        if (excluded > 0) warnings.add(excluded+" shared peptide IDs excluded. Review assignments.tsv and --shared.");
        return sums;
    }

    private static void compute(Map<String,String> opts, boolean quantify, Path dir, Map<String,Object> meta,
                                List<String> warnings) throws IOException {
        var file = input(opts,"input");
        var e = new Evidence();
        e.read(file);
        file.check();
        var graph = new Graph(e);
        graph.write(dir,warnings);
        meta.put("evidence_sha256",file.sha256());
        meta.put("rejected_fragments",e.rejected);
        meta.put("q_threshold",LIMIT.doubleValue());
        meta.put("grouping","greedy_distinct_peptide_cover");
        if (e.rejected > 0) warnings.add(e.rejected+" fragment rows failed precursor q. Review the 0.01 cutoff.");
        if (!quantify) {
            try (var w = Files.newBufferedWriter(dir.resolve("required-q.tsv"))) {
                w.write("sample\tprotein_group\n");
                for (var g : graph.groups.values()) if (g.rank > 0) {
                    var samples = new TreeSet<String>();
                    for (String p : g.peptides) samples.addAll(e.areas.get(p).keySet());
                    for (String s : samples) w.write(s+"\t"+g.name+"\n");
                }
            }
            return;
        }

        String policy = FollowupSupport.required(opts,"shared");
        if (!Set.of("razor","unique").contains(policy)) throw new IOException("Set --shared to razor or unique");
        var d = input(opts,"design");
        var f = input(opts,"protein-q");
        var factors = design(d,e.samples);
        var qs = confidence(f,e,graph);
        d.check();
        f.check();
        meta.put("design_sha256",d.sha256());
        meta.put("protein_q_sha256",f.sha256());
        meta.put("shared",policy);
        var observed = new HashSet<Key>();
        var sums = allocate(dir,e,graph,policy.equals("razor"),observed,warnings);
        int failed = 0, unknown = 0, retained = 0;
        try (var w = Files.newBufferedWriter(dir.resolve("quantities.tsv"));
             var matrix = Files.newBufferedWriter(dir.resolve("protein-groups.tsv"))) {
            w.write("sample\tprotein_group\tq\tarea\tvolume_factor\tintensity\tstatus\n");
            matrix.write("Protein IDs\t"+String.join("\t",factors.keySet())+"\n");
            for (var g : graph.groups.values()) {
                if (g.rank == 0) continue;
                matrix.write(g.name);
                for (var col : factors.entrySet()) {
                    Key key = new Key(col.getKey(),g.name);
                    var raw = sums.get(key);
                    String q = qs.get(key), value = "NA", status;
                    if (!observed.contains(key)) status = "UNOBSERVED";
                    else if (q == null) throw new IOException("Missing protein q for "+key+". Fill required-q.tsv or use NA");
                    else if (q.equals("NA")) { status = "UNKNOWN_Q"; unknown++; }
                    else if (new BigDecimal(q).compareTo(LIMIT) > 0) { status = "FAILED_Q"; failed++; }
                    else if (raw == null) status = "UNASSIGNED";
                    else {
                        BigDecimal v = raw.multiply(col.getValue());
                        if (!Double.isFinite(v.doubleValue()) || (v.signum() > 0 && v.doubleValue() == 0))
                            throw new IOException("Rescale areas or volume factors to avoid numeric overflow or underflow");
                        value = v.stripTrailingZeros().toPlainString();
                        status = "PASS";
                        retained++;
                    }
                    matrix.write("\t"+value);
                    w.write(key.sample+"\t"+g.name+"\t"+(q == null ? "NA" : q)+"\t"
                            +(raw == null ? "NA" : raw.toPlainString())+"\t"+col.getValue().toPlainString()
                            +"\t"+value+"\t"+status+"\n");
                }
                matrix.write("\n");
            }
        }
        if (failed + unknown > 0) warnings.add("Excluded protein groups by sample ("+failed+" failed q, "
                +unknown+" unknown). Review quantities.tsv. Shared areas were never reassigned.");
        if (retained == 0) warnings.add("No usable intensities. Check confidence values and peptide assignments.");
        meta.put("quantified_cells",retained);
    }

    private static void ratios(Map<String,String> opts, Path dir, Map<String,Object> meta,
                               List<String> warnings) throws IOException {
        Pin file = input(opts,"input");
        var seen = new HashSet<String>();
        int different = 0;
        try (var rows = open(file.path(),"row_id","fold_change","reported_log2");
             var w = Files.newBufferedWriter(dir.resolve("ratios.tsv"))) {
            w.write("row_id\tfold_change\treported_log2\tcalculated_log2\tabsolute_error\n");
            for (var row : rows) {
                String key = id(field(row,"row_id"));
                if (!seen.add(key)) throw new IOException("Duplicate row_id");
                double fc = number(field(row,"fold_change"),"fold_change");
                if (fc <= 0) throw new IOException("Use positive linear fold changes");
                double reported = number(field(row,"reported_log2"),"reported_log2");
                double result = Math.log(fc)/Math.log(2), error = Math.abs(result-reported);
                if (error > 1e-6) different++;
                w.write(key+"\t"+fc+"\t"+reported+"\t"+result+"\t"+error+"\n");
            }
        }
        file.check();
        if (seen.isEmpty()) throw new IOException("No ratios to compare");
        if (different > 0) warnings.add(different+" rows differ by more than 1e-6. Inspect rounding and log base in ratios.tsv.");
        meta.put("input_sha256",file.sha256());
        meta.put("ratio_count",seen.size());
    }
}
