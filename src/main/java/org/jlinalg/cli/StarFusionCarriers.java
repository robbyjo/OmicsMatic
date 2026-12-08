/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;

/** The two carrier and reporting filters in the P227 analysis notebooks. */
final class StarFusionCarriers {
    private StarFusionCarriers() {}
    static final String HELP = """
        star-fusion carriers --associations carrier-genes.tsv --assays assays.tsv --out NEW
          Associations: variant_id,misexpressed_gene,sample for every known carrier and focal
          cis association. Use unversioned Ensembl gene IDs as in P227; matching is a literal
          case-sensitive substring of the STAR-Fusion gene field, preferring left matches.
          Assays: sample,stage,status,file. Stage is discovery or validation. Complete assays
          (status complete) require the original call TSV[.gz], relative to the assay manifest
          or absolute. A header-only file is an assayed negative. Use not_run and an empty
          file field for an unassayed library. Missing sample/stage entries are unassessed.
          events.tsv separates exact per-variant support from the notebooks' retention rule;
          variants.tsv includes zero-call variants; pairs.tsv summarizes observed gene pairs.
        """;
    private record Assay(String sample, String stage) {}
    private record Event(String name, String left, String right) {}
    private record Call(Event event, String leftGene, String rightGene) {}
    private record Result(String variant, int carriers, int completed, Map<Event,Set<String>> support) {}
    private interface Consume { void row(String[] fields) throws IOException; }

    private static void read(Path file, List<String> wanted, Consume sink) throws IOException {
        try (var in = FollowupSupport.textReader(file)) {
            String line = in.readLine();
            if (line == null) throw new IOException("Missing TSV header in " + file);
            String[] header = line.split("\t", -1);
            var indices = new LinkedHashMap<String,Integer>();
            for (int i = 0; i < header.length; i++) {
                String name = header[i].strip();
                if (name.equals("#FusionName")) name = "FusionName";
                if (indices.put(name, i) != null) throw new IOException("Duplicate TSV column " + name + " in " + file);
            }
            var positions = new int[wanted.size()];
            for (int i = 0; i < positions.length; i++) {
                Integer j = indices.get(wanted.get(i));
                if (j == null) throw new IOException("Missing " + wanted.get(i) + " in " + file);
                positions[i] = j;
            }
            int number = 1;
            while ((line = in.readLine()) != null) {
                number++;
                if (line.isBlank()) continue;
                String[] fields = line.split("\t", -1);
                if (fields.length != header.length) throw new IOException("Wrong field count at " + file + ":" + number);
                String[] selected = new String[positions.length];
                for (int i = 0; i < positions.length; i++) {
                    selected[i] = fields[positions[i]].strip();
                    if (selected[i].isEmpty() && !wanted.get(i).equals("file"))
                        throw new IOException("Empty " + wanted.get(i) + " at " + file + ":" + number);
                }
                sink.row(selected);
            }
        }
    }

    static void run(Map<String,String> options, Path dir, Map<String,Object> manifest, List<String> warnings) throws Exception {
        Path associations = ExpansionHunterCli.input(options, "associations", manifest);
        Path assays = ExpansionHunterCli.input(options, "assays", manifest).toAbsolutePath();
        var variants = new LinkedHashMap<String,Map<String,Set<String>>>();
        read(associations, List.of("variant_id","misexpressed_gene","sample"), f ->
            variants.computeIfAbsent(f[0], k -> new LinkedHashMap<>())
                    .computeIfAbsent(f[2], k -> new LinkedHashSet<>()).add(f[1]));
        if (variants.isEmpty()) throw new IOException("No carrier association rows.");
        var known = new HashSet<Assay>();
        var files = new ArrayList<Map<String,String>>();
        var calls = new LinkedHashMap<Assay,List<Call>>();
        read(assays, List.of("sample","stage","status","file"), f -> {
            var key = new Assay(f[0],f[1]);
            if (!List.of("discovery","validation").contains(f[1])) throw new IOException("Unknown stage " + f[1]);
            if (!known.add(key)) throw new IOException("Duplicate sample/stage in assay manifest: " + key);
            if (f[2].equals("not_run") && f[3].isEmpty()) return;
            if (!f[2].equals("complete") || f[3].isEmpty()) throw new IOException("Complete requires a call file; not_run requires an empty file field.");
            var sampleCalls = new ArrayList<Call>();
            Path file = assays.resolveSibling(f[3]);
            read(file, List.of("FusionName","LeftGene","LeftBreakpoint","RightGene","RightBreakpoint"),
                    r -> sampleCalls.add(new Call(new Event(r[0], r[2], r[4]), r[1], r[3])));
            files.add(Map.of("sample",f[0],"stage",f[1],"file",f[3],"sha256",FollowupSupport.hash(file)));
            calls.put(key, sampleCalls);
        });

        try (var events = Files.newBufferedWriter(dir.resolve("events.tsv"));
             var perVariant = Files.newBufferedWriter(dir.resolve("variants.tsv"));
             var pairs = Files.newBufferedWriter(dir.resolve("pairs.tsv"))) {
            events.write("stage\tvariant_id\tfusion_name\tleft_breakpoint\tright_breakpoint\tcarriers\tassayed\tsupporting_carriers\tcarrier_status\tnotebook_retained\n");
            perVariant.write("stage\tvariant_id\tcarriers\tassayed\tobserved_events\tfully_supported_events\tstatus\n");
            pairs.write("stage\tfusion_name\tobserved_variant_events\tfully_supported_variant_events\tnotebook_retained_variant_events\n");
            int incomplete = 0;
            for (String stage : List.of("discovery","validation")) {
                var results = new ArrayList<Result>();
                var eligibleEvents = new HashSet<Event>();
                var eligibleVariants = new HashSet<String>();
                for (var entry : variants.entrySet()) {
                    var support = new LinkedHashMap<Event,Set<String>>();
                    int completed = 0;
                    for (var sample : entry.getValue().entrySet()) {
                        List<Call> found = calls.get(new Assay(sample.getKey(), stage));
                        if (found == null) continue;
                        completed++;
                        for (String gene : sample.getValue()) {
                            boolean left = found.stream().anyMatch(c -> c.leftGene().contains(gene));
                            for (Call c : found) {
                                if ((left ? c.leftGene() : c.rightGene()).contains(gene))
                                    support.computeIfAbsent(c.event(), k -> new LinkedHashSet<>()).add(sample.getKey());
                            }
                        }
                    }
                    int n = entry.getValue().size(), full = 0;
                    for (var e : support.entrySet()) {
                        if (e.getValue().size() == n) {
                            eligibleEvents.add(e.getKey());
                            eligibleVariants.add(entry.getKey());
                            full++;
                        }
                    }
                    if (completed < n) incomplete++;
                    String status = full > 0 ? "supported" : completed < n ? "incomplete_assays" : "no_fully_supported_event";
                    perVariant.write(String.join("\t",stage,entry.getKey(),""+n,""+completed,""+support.size(),""+full,status)+"\n");
                    results.add(new Result(entry.getKey(),n,completed,support));
                }
                var pairCounts = new LinkedHashMap<String,int[]>();
                for (Result r : results) {
                    for (var row : r.support().entrySet()) {
                        Event e = row.getKey();
                        int supporting = row.getValue().size();
                        boolean full = supporting == r.carriers();
                        boolean kept = stage.equals("discovery") ? eligibleEvents.contains(e) : eligibleVariants.contains(r.variant());
                        String status = full ? "all_carriers_supported" : supporting < r.completed() ? "observed_absence" : "incomplete_assays";
                        events.write(String.join("\t",stage,r.variant(),e.name(),e.left(),e.right(),""+r.carriers(),
                                ""+r.completed(),""+supporting,status,Boolean.toString(kept))+"\n");
                        int[] counts = pairCounts.computeIfAbsent(e.name(), k -> new int[3]);
                        counts[0]++;
                        if (full) counts[1]++;
                        if (kept) counts[2]++;
                    }
                }
                for (var pair : pairCounts.entrySet()) {
                    int[] n = pair.getValue();
                    pairs.write(String.join("\t",stage,pair.getKey(),""+n[0],""+n[1],""+n[2])+"\n");
                }
            }
            if (incomplete > 0) warnings.add(incomplete + " variant/stage denominators contain an unassayed carrier.");
        }
        manifest.put("carrier_variants",variants.size());
        manifest.put("completed_assays",calls.size());
        manifest.put("assay_call_files", files);
        warnings.add("The supplied cis associations define the carrier denominator. A retained notebook row can refer to a partly supported event. Inspect carrier_status for exact per-variant evidence.");
    }
}
