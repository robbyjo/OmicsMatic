/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Explicit biological units and one joint family of artMS pairs or named MSstats weights. */
final class ArtmsDesign {
    final boolean paired;
    final boolean planning;
    final List<String> groups;
    final List<MsstatsFixedEffects.Weights> contrasts;
    private final Map<String,Map<String,Set<String>>> observed = new HashMap<>();
    private final Map<String, MsstatsDdaData.Run> expected = new TreeMap<>();

    private ArtmsDesign(boolean paired, boolean planning, List<String> groups,
                        List<MsstatsFixedEffects.Weights> contrasts) {
        this.paired = paired;
        this.planning = planning;
        this.groups = groups;
        this.contrasts = contrasts;
    }

    static ArtmsDesign read(Path file, String design, Path dir, Map<String,Object> manifest) throws IOException {
        boolean paired = "paired".equals(design);
        if (design != null && !paired && !"independent".equals(design))
            throw new IOException("Choose paired or independent for --design");
        List<String> lines;
        try (var in = GwasE2gTsv.open(file)) {
            lines = in.lines().toList();
        }
        if (lines.isEmpty()) throw new IOException("Supply at least one contrast");
        boolean matrix = lines.get(0).startsWith("Label\t");
        if (design == null && (matrix || lines.size() != 1))
            throw new IOException("Specify --design paired or independent for multiple pairs or a weight matrix");
        Path weights = dir.resolve("contrast-weights.tsv");
        List<String> groups;
        List<MsstatsFixedEffects.Weights> hypotheses;
        if (matrix) {
            String[] header = lines.get(0).split("\t",-1);
            groups = List.of(header).subList(1,header.length);
            for (String name : groups) identifier(name);
            hypotheses = MsstatsFixedEffects.readContrasts(file,groups);
            for (var row : hypotheses) identifier(row.label());
            // Preserve the supplied weights, including columns with all zero coefficients.
            java.nio.file.Files.write(weights,lines);
        } else {
            var names = new LinkedHashSet<String>();
            for (String label : lines) {
                if (!label.matches("[A-Za-z0-9_]+-[A-Za-z0-9_]+"))
                    throw new IOException("Supply A-B lines without a header, or a Label weight matrix with --design");
                String[] pair = label.split("-");
                if (pair[0].equals(pair[1])) throw new IOException("Choose two distinct conditions in " + label);
                names.addAll(List.of(pair));
            }
            groups = design == null ? List.copyOf(names) : names.stream().sorted().toList();
            var header = new ArrayList<>(List.of("Label"));
            header.addAll(groups);
            try (var table = output(dir,"contrast-weights.tsv",header.toArray(String[]::new))) {
                for (String label : lines) {
                    var row = new ArrayList<>(List.of(label));
                    String[] pair = label.split("-");
                    for (String name : groups)
                        row.add(name.equals(pair[0]) ? "1" : name.equals(pair[1]) ? "-1" : "0");
                    table.printRecord(row.toArray());
                }
            }
            hypotheses = MsstatsFixedEffects.readContrasts(weights,groups);
        }
        manifest.put("requested_design",paired ? "paired" : "independent");
        manifest.put("contrast_format",matrix ? "MSstats weights" : "artMS pairs");
        manifest.put("selected_conditions",groups);
        manifest.put("contrast_labels",hypotheses.stream().map(MsstatsFixedEffects.Weights::label).toList());
        if (hypotheses.size()==1) manifest.put("contrast",hypotheses.get(0).label());
        return new ArtmsDesign(paired,!paired && !matrix && lines.size()==1,groups,hypotheses);
    }

    private static void identifier(String value) throws IOException {
        if (!ArtmsNativeTable.design(value).equals(value.strip()) || value.contains("\""))
            throw new IOException("Use unquoted, unpadded condition and contrast names");
    }

    void addRun(String run, String group, String subject) throws IOException {
        if (expected.putIfAbsent(run,new MsstatsDdaData.Run(run,group,subject)) != null)
            throw new IOException("Duplicate Run " + run + ". Use a distinct run ID for each raw file");
    }

    void validate(Map<String,Object> manifest) throws IOException {
        var bySubject = new TreeMap<String,Set<String>>();
        var conditions = new HashSet<String>();
        for (var run : expected.values()) {
            var seen = bySubject.computeIfAbsent(run.subject(),k -> new HashSet<>());
            if (!paired && !seen.isEmpty())
                throw new IOException("Use unique BioReplicate IDs for independent subjects. "
                        + "Choose --design paired only for verified repeated measurements");
            if (!seen.add(run.group()))
                throw new IOException("Duplicate subject and condition. Use one light run per subject and condition");
            conditions.add(run.group());
        }
        for (String group : groups) if (!conditions.contains(group))
            throw new IOException("Contrast condition absent from keys: " + group);
        if (paired) {
            if (bySubject.size()<2) throw new IOException("At least two subjects are needed for paired comparisons");
            for (var subject : bySubject.entrySet()) if (subject.getValue().size()!=groups.size())
                throw new IOException("Incomplete paired keys for " + subject.getKey()
                        + ". Supply one run per selected condition for every subject");
        }
        manifest.put("selected_subjects",bySubject.size());
        manifest.put("selected_runs",expected.size());
    }

    /** The model engine infers repetition from the summaries. Fail if a whole run was lost. */
    void checkSummaries(MsstatsDdaData data, Path path) throws IOException {
        for (var run : data.runs)
            if (!run.equals(expected.get(run.id()))) throw new IOException("Unexpected prepared run " + run.id());
        var missing = new TreeSet<>(expected.keySet());
        try (var table = PhmTables.open(path,"originalRUN","SUBJECT","GROUP","Protein")) {
            for (var row : table) {
                var r = new MsstatsDdaData.Run(row.get("originalRUN"),row.get("GROUP"),row.get("SUBJECT"));
                if (!r.equals(expected.get(r.id()))) throw new IOException("Unexpected summary keys for " + r.id());
                missing.remove(r.id());
                if (paired) observed.computeIfAbsent(row.get("Protein"),k -> new HashMap<>())
                        .computeIfAbsent(r.group(),k -> new HashSet<>()).add(r.subject());
            }
        }
        if (!missing.isEmpty()) throw new IOException("No usable protein summaries for " + missing.size()
                + " selected run(s), including " + missing.first() + ". Check keys, filters and measured intensities");
    }

    int completeSubjects(String protein, MsstatsFixedEffects.Weights row) {
        var present = observed.get(protein);
        Set<String> intersection = null;
        for (int i=0;i<groups.size();i++) if (row.values()[i]!=0) {
            var subjects = present.get(groups.get(i));
            if (subjects==null) return 0;
            if (intersection==null) intersection = new HashSet<>(subjects);
            else intersection.retainAll(subjects);
        }
        return intersection.size();
    }
}
