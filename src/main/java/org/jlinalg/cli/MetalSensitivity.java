/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.AnalysisFileSupport.Pin;
import static org.jlinalg.cli.VariantScoreAnalysis.*;
import static org.jlinalg.cli.FollowupSupport.required;

/** Refit named analyses and holdouts, preserving cohort order within each analysis. */
final class MetalSensitivity {
    private MetalSensitivity() {}

    static final String HELP = """
            metal-native --scheme stderr|samplesize --cohorts FILE --out NEW
              [--statistic z] [--alleles forward]
              [--leave-one-out true | --exclusions FILE] [--gc off|auto|LAMBDA] [--post-gc MODE]
              [--overlap on --z-cutoff 1] [--frequency-map FILE --frequency-cohort NAME]
              [--singleton-cohort NAME]
              Tab-separated cohort file: analysis, cohort, file and optional gc.
              Exclusions: analysis, panel, exclude. Repeat the panel to omit multiple cohorts.
              Inspect runs.tsv, membership.tsv, panel comparison.tsv and WARNINGS.md.
              Missing inputs skip (3). Correct invalid designs or data (2) and use fresh output.
              See docs/literature/metal-sensitivity.md for examples and comparison limits.

            """;
    static final Set<String> OPTIONS = Set.of("scheme","statistic","alleles","cohorts","exclusions","leave-one-out",
            "gc","post-gc","overlap","z-cutoff","frequency-map","frequency-cohort","singleton-cohort","out");

    private record Study(String name, Path file, String gc) {}
    private static final class Analysis {
        final Map<String,Study> studies = new LinkedHashMap<>();
        final Map<String,Set<String>> panels = new LinkedHashMap<>();
    }

    private static String label(String value) throws IOException {
        if (value.equals("-") || value.isBlank() || value.chars().anyMatch(c -> Character.isWhitespace(c) || Character.isISOControl(c))
                || value.contains(",") || value.contains("\""))
            throw new IOException("Reserve - for missing. Use names without whitespace, quotes or commas");
        return value;
    }

    private static Map<String,Analysis> readStudies(Pin pin, Map<String,String> opts) throws IOException {
        var groups = new LinkedHashMap<String,Analysis>();
        try (var in = FollowupSupport.textReader(pin.path())) {
            String header = in.readLine();
            boolean perStudy = "analysis\tcohort\tfile\tgc".equals(header);
            if (!perStudy && !"analysis\tcohort\tfile".equals(header))
                throw new IOException("Use TSV columns analysis, cohort, file and optionally gc");
            if (perStudy && opts.containsKey("gc"))
                throw new IOException("Choose the gc column or one shared --gc value");
            for (String line; (line = in.readLine()) != null;) {
                String[] row = line.split("\t",-1);
                if (row.length != (perStudy ? 4 : 3) || row[2].isBlank() || !row[2].equals(row[2].strip()))
                    throw new IOException("Check the cohort table width and unpadded file paths");
                var group = groups.computeIfAbsent(label(row[0]), key -> new Analysis());
                String gc = perStudy ? row[3] : opts.getOrDefault("gc","off");
                if (gc.isBlank() || gc.contains(",")) throw new IOException("Supply exactly one gc value per study");
                Path path = pin.path().getParent().resolve(row[2]).normalize();
                var study = new Study(label(row[1]),path,gc);
                if (group.studies.putIfAbsent(study.name,study) != null)
                    throw new IOException("Repeated cohort " + study.name + " in " + row[0]);
            }
        }
        if (groups.isEmpty()) throw new IOException("Supply at least one cohort");
        return groups;
    }

    private static void panels(Map<String,Analysis> groups, Pin exclusions, boolean loo) throws IOException {
        if (loo) {
            for (var group : groups.values()) {
                if (group.studies.size() < 2) throw new IOException("Leave-one-out needs at least two cohorts per analysis");
                for (String id : group.studies.keySet()) group.panels.put("without-" + id, Set.of(id));
            }
        }
        if (exclusions == null) return;
        try (var in = FollowupSupport.textReader(exclusions.path())) {
            if (!"analysis\tpanel\texclude".equals(in.readLine()))
                throw new IOException("Use exclusions columns analysis, panel, exclude in TSV order");
            boolean any = false;
            for (String line; (line = in.readLine()) != null;) {
                String[] row = line.split("\t",-1);
                if (row.length != 3) throw new IOException("Use three fields per exclusion");
                Analysis group = groups.get(row[0]);
                if (group == null || !group.studies.containsKey(row[2]))
                    throw new IOException("Unknown analysis or excluded cohort " + row[0] + " / " + row[2]);
                if (label(row[1]).equalsIgnoreCase("full")) throw new IOException("Reserve full for the baseline");
                var omit = group.panels.computeIfAbsent(row[1], key -> new LinkedHashSet<>());
                if (!omit.add(row[2])) throw new IOException("Repeated exclusion in panel " + row[1]);
                if (omit.size() == group.studies.size()) throw new IOException("Retain at least one cohort in " + row[1]);
                any = true;
            }
            if (!any) throw new IOException("Supply at least one exclusion or omit --exclusions");
        }
    }

    static void run(Map<String,String> opts, Path dir, Map<String,Object> manifest, List<String> warnings)
            throws IOException {
        boolean loo = PhmTables.flag(opts,"leave-one-out",false);
        if (loo && opts.containsKey("exclusions"))
            throw new IOException("Choose --leave-one-out true or --exclusions");
        if (opts.containsKey("frequency-map") != opts.containsKey("frequency-cohort"))
            throw new IOException("Use --frequency-map together with --frequency-cohort");
        var plan = AnalysisFileSupport.input(opts,"cohorts");
        var omit = opts.containsKey("exclusions") ? AnalysisFileSupport.input(opts,"exclusions") : null;
        var reference = opts.containsKey("frequency-map") ? AnalysisFileSupport.input(opts,"frequency-map") : null;
        var groups = readStudies(plan,opts);
        panels(groups,omit,loo);
        var hashes = new LinkedHashMap<String,String>();
        for (var pin : new Pin[]{plan,omit,reference})
            if (pin != null) hashes.put(pin.path().toString(),pin.sha256());
        int analysisNumber = 0, panelCount = 0;
        try (var runs = output(dir,"runs.tsv","analysis","panel","directory","cohorts","markers","excluded",
                    "omitted_only","sign_changes","strand_complements","overlap","frequency_cohort","singleton_cohort");
             var members = output(dir,"membership.tsv","analysis","panel","position","cohort","file","sha256","gc")) {
            for (var entry : groups.entrySet()) {
                String analysis = entry.getKey();
                var group = entry.getValue();
                for (String role : List.of("frequency-cohort","singleton-cohort"))
                    if (opts.containsKey(role) && !group.studies.containsKey(opts.get(role)))
                        throw new IOException("Unknown --" + role + " in " + analysis + ". Check the full roster");
                String root = "analysis-" + (++analysisNumber);
                Files.createDirectory(dir.resolve(root));
                var batch = new Batch(opts,analysis,group,dir,hashes,runs,members,warnings);
                var baseline = batch.fit("full", root + "/full", Set.of(), null);
                int index = 0;
                for (var panel : group.panels.entrySet())
                    batch.fit(panel.getKey(), root + "/panel-" + (++index), panel.getValue(), baseline);
                panelCount += index;
            }
        }
        for (var pin : new Pin[]{plan,omit,reference}) if (pin != null) pin.check();
        for (var input : hashes.entrySet())
            if (!FollowupSupport.hash(Path.of(input.getKey())).equals(input.getValue()))
                throw new IOException("File changed during batch. Restore " + input.getKey());
        if (opts.containsKey("statistic")) manifest.put("input_statistic","signed_z");
        if (opts.containsKey("alleles")) manifest.put("allele_mode","forward");
        manifest.put("batch_inputs_sha256",hashes);
        manifest.put("analysis_count",analysisNumber);
        manifest.put("restricted_fits",panelCount);
        warnings.add("Check membership.tsv for cohort order, genomic control and sample overlap. Verify full and restricted marker coverage before using a panel.");
        if (panelCount > 0) warnings.add("Comparison deltas are restricted minus full, before post-GC and singleton exclusions. The fits share data. Do not treat their differences as independent tests.");
    }

    private record Batch(Map<String,String> opts, String analysis, Analysis group, Path dir,
                         Map<String,String> hashes, TableWriter runs, TableWriter members,
                         List<String> warnings) {

        MetalInfluence.Baseline fit(String panel, String location, Set<String> excluded,
                                    MetalInfluence.Baseline baseline) throws IOException {
            String context = analysis + " / " + panel + ". ";
            var selected = group.studies.values().stream().filter(s -> !excluded.contains(s.name)).toList();
            var options = new LinkedHashMap<String,String>();
            options.put("scheme",required(opts,"scheme"));
            for (String name : List.of("overlap","z-cutoff","post-gc","statistic","alleles"))
                if (opts.containsKey(name)) options.put(name,opts.get(name));
            if (selected.size() == 1 && baseline != null && "on".equalsIgnoreCase(options.get("overlap"))) {
                options.remove("overlap");
                options.remove("z-cutoff");
                warnings.add(context + "One study remains. Overlap estimation does not apply.");
            }
            String frequency = opts.get("frequency-cohort"), singleton = opts.get("singleton-cohort");
            var gc = new StringJoiner(",");
            for (int i = 0; i < selected.size(); i++) {
                Study study = selected.get(i);
                String position = Integer.toString(i+1);
                options.put("study" + position, study.file.toString());
                gc.add(study.gc);
                if (study.name.equals(frequency)) {
                    options.put("frequency-study",position);
                    options.put("frequency-map",opts.get("frequency-map"));
                }
                if (study.name.equals(singleton)) options.put("exclude-singletons-from",position);
            }
            options.put("gc",gc.toString());
            var local = new ArrayList<String>();
            var metadata = new LinkedHashMap<String,Object>();
            Path folder = Files.createDirectory(dir.resolve(location));
            MetalNative.Job job;
            try {
                job = new MetalNative.Job(options, selected.size());
                for (int i = 0; i < selected.size(); i++) {
                    var study = selected.get(i);
                    var pin = job.studies.get(i);
                    String old = hashes.putIfAbsent(pin.path().toString(),pin.sha256());
                    if (old != null && !old.equals(pin.sha256()))
                        throw new IOException("Study changed between fits. Restore " + pin.path());
                    members.printRecord(analysis,panel,i+1,study.name,pin.path(),pin.sha256(),study.gc);
                }
                job.run(folder,metadata,local);
                if (job.reference != null && !metadata.get("frequency_map_sha256").equals(
                        hashes.get(Path.of(options.get("frequency-map")).toAbsolutePath().normalize().toString())))
                    throw new IOException("Frequency map changed during batch. Restore the original");
            } catch (Unavailable e) {
                throw new Unavailable(context + e.getMessage());
            } catch (IOException e) {
                throw new IOException(context + e.getMessage(),e);
            }
            var counts = baseline == null ? null : baseline.compare(job.markers, folder);
            if (counts != null && counts.complements() > 0)
                local.add(counts.complements() + " marker labels are strand complements in the refit. Comparisons use the full fit allele labels. Check strands.");
            if (counts != null && counts.omitted() > 0)
                local.add(counts.omitted() + " markers occurred only in excluded cohorts. Check OMITTED_ONLY in comparison.tsv.");
            if (frequency != null && job.reference == null) local.add("Frequency cohort omitted. The map was not applied.");
            if (singleton != null && job.exclude == 0) local.add("Singleton cohort omitted. No downstream.tsv filter applied.");
            if (selected.size() == 1) local.add("Single-cohort result. Heterogeneity is uninformative.");
            for (String message : local) warnings.add(context + message);
            runs.printRecord(analysis,panel,location,selected.size(),job.markers.size(),
                    excluded.isEmpty() ? "-" : String.join(",",excluded),
                    counts == null ? "NA" : counts.omitted(), counts == null ? "NA" : counts.reversals(),
                    counts == null ? "NA" : counts.complements(),job.overlap,
                    job.reference == null ? "-" : frequency, job.exclude == 0 ? "-" : singleton);
            return baseline == null && !group.panels.isEmpty() ?
                    new MetalInfluence.Baseline(job.markers,job.stderr) : null;
        }
    }
}
