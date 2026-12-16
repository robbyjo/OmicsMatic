/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.attribute.BasicFileAttributes;
import java.util.*;
import org.apache.commons.csv.*;

/** Selects already annotated alterations, preserving event identity and cohort row order. */
final class OncoKbExport {
    private OncoKbExport() {}
    static final Set<String> OPTIONS = Set.of("input","annotations","keys","out","label-column","keep-labels","data-version","sample-column","event-keys","sample-roster");
    private static final String MATCHED_COLUMN = "ONCOKB_MATCHED_LABEL";
    record Source(Path path, BasicFileAttributes initial) {
        static Source open(Map<String,String> opts, String key, Map<String,Object> manifest) throws IOException {
            Path path = Path.of(FollowupSupport.required(opts,key)).toAbsolutePath().normalize();
            if (!Files.isRegularFile(path)) throw new VariantScoreAnalysis.Unavailable("Supply the "+key+" TSV at "+path);
            var src = new Source(path, Files.readAttributes(path,BasicFileAttributes.class));
            manifest.put(key+"_sha256",FollowupSupport.hash(path));
            return src;
        }
        void verify() throws IOException {
            var after = Files.readAttributes(path,BasicFileAttributes.class);
            if (initial.size()!=after.size() || !initial.lastModifiedTime().equals(after.lastModifiedTime()) ||
                    !Objects.equals(initial.fileKey(),after.fileKey()))
                throw new IOException("The annotation input changed during the run. Supply a stable file at "+path);
        }
    }
    private record Match(String label, long rows, boolean ambiguous) {
        Match add(String next) { return new Match(label, rows + 1, ambiguous || !label.equals(next)); }
    }
    private record CountKey(String decision, String label) {}
    static void run(Map<String,String> opts, Path out, Map<String,Object> manifest, List<String> warnings) throws IOException {
        String labelColumn = opts.getOrDefault("label-column","ONCOGENIC");
        boolean join = opts.containsKey("annotations");
        if (join != opts.containsKey("keys")) throw new IOException("Supply --annotations and --keys together for an exact export match");
        List<String> keys = join ? names(FollowupSupport.required(opts,"keys")) : List.of();
        if (keys.contains(labelColumn)) throw new IOException("Choose event identifiers for --keys and a separate --label-column");
        Set<String> keep = new TreeSet<>();
        for (String label : names(opts.getOrDefault("keep-labels","Oncogenic,Likely Oncogenic"))) {
            if (missing(label)) throw new IOException("Missing-value markers are ineligible for --keep-labels");
            keep.add(label.toLowerCase(Locale.ROOT));
        }
        var input = Source.open(opts,"input",manifest);
        var index = new HashMap<List<String>,Match>();
        if (join) index(Source.open(opts,"annotations",manifest),index,keys,labelColumn,manifest,warnings);
        boolean requestedBurden = opts.containsKey("sample-column") || opts.containsKey("event-keys") || opts.containsKey("sample-roster");
        OncoKbBurden burden = requestedBurden ? new OncoKbBurden(opts,manifest) : null;
        var counts = new LinkedHashMap<CountKey,Long>();
        long total = 0, retained = 0, incomplete = 0, ambiguous = 0, unmatched = 0;
        try (var data = table(input.path)) {
            requireColumns(data, join ? keys : List.of(labelColumn));
            if (burden!=null) requireColumns(data,burden.columns());
            var selectedHeader = new ArrayList<>(data.getHeaderNames());
            if (join && selectedHeader.contains(MATCHED_COLUMN)) throw new IOException("Rename the preexisting column "+MATCHED_COLUMN);
            if (join) selectedHeader.add(MATCHED_COLUMN);
            try (var selected = VariantScoreAnalysis.output(out,"selected.tsv", selectedHeader.toArray(String[]::new));
                 var audit = VariantScoreAnalysis.output(out,"rows.tsv","input_row","match_status","annotation_rows","source_label","decision")) {
                for (CSVRecord row : data) {
                    checkWidth(row,data);
                    total++;
                    String matchStatus = "DIRECT";
                    Match match;
                    if (join) {
                        var key = key(row,keys);
                        match = key == null ? null : index.get(key);
                        if (key == null) {matchStatus = "INCOMPLETE_KEY"; incomplete++;}
                        else if (match == null) {matchStatus = "UNMATCHED"; unmatched++;}
                        else if (match.ambiguous) {matchStatus = "CONFLICTING_LABELS"; ambiguous++;}
                        else matchStatus = "MATCHED";
                    } else match = new Match(row.get(labelColumn),1,false);
                    String raw = match == null || match.ambiguous ? "" : match.label;
                    String decision;
                    if (match == null || match.ambiguous) decision = matchStatus;
                    else if (missing(raw)) decision = "NO_LABEL";
                    else decision = keep.contains(raw.strip().toLowerCase(Locale.ROOT)) ? "RETAINED" : "OTHER_LABEL";
                    audit.printRecord(total, matchStatus, match == null ? 0 : match.rows, raw, decision);
                    if (burden!=null) burden.observe(row,decision,raw);
                    counts.merge(new CountKey(decision,raw),1L,Long::sum);
                    if (decision.equals("RETAINED")) {
                        retained++;
                        var values = new ArrayList<>(row.toList());
                        if (join) values.add(raw);
                        selected.printRecord(values.toArray());
                    }
                }
            }
        }
        input.verify();
        if (burden!=null) burden.write(out,manifest,warnings);
        try (var summary = VariantScoreAnalysis.output(out,"counts.tsv","decision","source_label","input_rows")) {
            for (var entry : counts.entrySet()) summary.printRecord(entry.getKey().decision,entry.getKey().label,entry.getValue());
        }
        String version = opts.getOrDefault("data-version","unreported").strip();
        if (version.isEmpty()) throw new IOException("Supply a nonempty --data-version or omit it for an unreported release");
        manifest.put("annotation_data_version",version);
        manifest.put("label_column",labelColumn);
        manifest.put("retained_labels_case_insensitive",List.copyOf(keep));
        manifest.put("exact_key_columns",keys);
        manifest.put("input_rows",total);
        manifest.put("selected_rows",retained);
        if (version.equalsIgnoreCase("unreported")) warnings.add("The annotation release is unreported. Supply --data-version when the source identifies it.");
        if (incomplete+unmatched+ambiguous>0)
            warnings.add("Review rows.tsv before interpreting unselected events. Incomplete keys: "+incomplete+", unmatched: "+unmatched+", conflicting annotation labels: "+ambiguous+". Check allele, event type and tumor context against the same release.");
        if (retained==0) warnings.add("No input events were selected. Check the source label column, inclusion labels and input rows.");
    }

    private static void index(Source source, Map<List<String>,Match> entries, List<String> keys, String column,
                              Map<String,Object> manifest, List<String> warnings) throws IOException {
        long total = 0, incomplete = 0;
        try (var data = table(source.path)) {
            requireColumns(data,keys);
            requireColumns(data,List.of(column));
            for (var row : data) {
                checkWidth(row,data);
                total++;
                var tuple = key(row,keys);
                if (tuple == null) { incomplete++; continue; }
                String label = row.get(column);
                entries.compute(tuple,(k,prior) -> prior == null ? new Match(label,1,false) : prior.add(label));
            }
        }
        source.verify();
        manifest.put("annotation_rows",total);
        manifest.put("annotation_distinct_complete_keys",entries.size());
        manifest.put("annotation_rows_without_complete_key",incomplete);
        if (incomplete>0) warnings.add(incomplete+" annotation rows lack a complete event key. Check the lookup export and the --keys columns.");
    }

    static CSVParser table(Path file) throws IOException {
        var reader = IntogenTables.reader(file);
        try {
            reader.mark(1);
            if (reader.read() != 0xfeff) reader.reset();
            return CSVFormat.TDF.builder().setHeader().setSkipHeaderRecord(true).setIgnoreEmptyLines(true)
                    .setCommentMarker('#').setIgnoreSurroundingSpaces(false).setDuplicateHeaderMode(DuplicateHeaderMode.DISALLOW)
                    .get().parse(reader);
        } catch (RuntimeException | IOException ex) {
            reader.close();
            throw ex;
        }
    }

    static List<String> names(String argument) throws IOException {
        List<String> names = Arrays.stream(argument.split(",",-1)).map(String::strip).toList();
        if (names.stream().anyMatch(String::isEmpty) || new HashSet<>(names).size()!=names.size())
            throw new IOException("Supply a comma-separated list of distinct nonempty names");
        return names;
    }

    static void requireColumns(CSVParser data, List<String> names) throws IOException {
        for (String name : names)
            if (!data.getHeaderMap().containsKey(name)) throw new IOException("Missing TSV column '"+name+"'. Check the export header and column options");
    }

    static void checkWidth(CSVRecord row,CSVParser data) throws IOException {
        if (row.size()!=data.getHeaderNames().size()) throw new IOException("TSV data record "+row.getRecordNumber()+" has the wrong field count");
    }

    static List<String> key(CSVRecord row,List<String> names) {
        List<String> values = new ArrayList<>(names.size());
        for (String name : names) {
            String value = row.get(name);
            if (missing(value)) return null;
            values.add(value);
        }
        return values;
    }

    static boolean missing(String value) {
        return switch (value.strip().toUpperCase(Locale.ROOT)) {
            case "", ".", "NA", "N/A", "NULL" -> true;
            default -> false;
        };
    }
}
