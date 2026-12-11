/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedWriter;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;

/** Recreates the Reprint spectral-count and intensity reports from FragPipe's combined protein table. */
final class FragPipeReprint {
    private FragPipeReprint() {}
    private static final String HELP = """
            fragpipe reprint --input combined_protein.tsv[.gz] --annotation experiment_annotation.tsv
                             [--sample-column sample] --out NEW_DIRECTORY
            Supply an annotation with one condition per experiment. Reports retain the combined protein
            table's row order and experiment labels. Spectral counts include every group. Intensity uses
            the razor Intensity columns, formats zeros as 0 and omits groups with zero in every experiment.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || (args.length == 1 && Set.of("help", "-h", "--help").contains(args[0]))) {
            out.print(HELP);
            return 0;
        }
        try {
            var opts = FollowupSupport.options(args, Set.of("input", "annotation", "sample-column", "out"));
            Path report = Path.of(FollowupSupport.required(opts, "input"));
            Path annotation = Path.of(FollowupSupport.required(opts, "annotation"));
            return VariantScoreAnalysis.execute("FragPipe", "reprint", opts, out, err, (dir, manifest, warnings) -> {
                if (!Files.isRegularFile(report) || !Files.isRegularFile(annotation))
                    throw new VariantScoreAnalysis.Unavailable("Supply the FragPipe protein report and sample annotation");
                String annotationHash = FollowupSupport.hash(annotation);
                var groups = readGroups(annotation, opts.getOrDefault("sample-column", "sample"));
                writeReports(report, groups, dir, manifest, warnings);
                if (!annotationHash.equals(FollowupSupport.hash(annotation)) ||
                        (manifest.get("input_sha256") instanceof Map<?,?> hashes
                                && !FollowupSupport.hash(report).equals(hashes.get("input"))))
                    throw new IOException("An input changed during reporting. Retry with stable inputs");
                manifest.put("annotation_sha256", annotationHash);
            });
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. " + e.getMessage() + ". See fragpipe reprint --help.");
            return 2;
        }
    }

    private static List<String> header(String line) {
        if (line == null) throw new IllegalArgumentException("Input has no header");
        var fields = List.of((line.startsWith("\uFEFF") ? line.substring(1) : line).split("\t", -1));
        if (new HashSet<>(fields).size() != fields.size() || fields.stream().anyMatch(String::isBlank))
            throw new IllegalArgumentException("Expected distinct nonempty column names");
        return fields;
    }

    private static int column(List<String> header, String label) {
        int i = header.indexOf(label);
        if (i < 0) throw new IllegalArgumentException("Missing column '" + label + "'");
        return i;
    }

    private static Map<String,String> readGroups(Path path, String sampleColumn) throws IOException {
        if (sampleColumn.equals("condition")) throw new IllegalArgumentException("Choose a distinct sample column");
        var groups = new LinkedHashMap<String,String>();
        try (var reader = FollowupSupport.textReader(path)) {
            var header = header(reader.readLine());
            int sample = column(header, sampleColumn), condition = column(header, "condition");
            String line;
            while ((line = reader.readLine()) != null) {
                String[] row = line.split("\t", -1);
                if (row.length != header.size() || row[sample].isBlank() || row[condition].isBlank())
                    throw new IllegalArgumentException("Each annotation row must supply an experiment and condition");
                var old = groups.putIfAbsent(row[sample], row[condition]);
                if (old != null && !old.equals(row[condition]))
                    throw new IllegalArgumentException("Conflicting conditions for experiment '" + row[sample] + "'");
            }
        }
        if (groups.isEmpty()) throw new IllegalArgumentException("The annotation has no experiment rows");
        return groups;
    }

    private static void headings(BufferedWriter output, List<String> ids, String suffix, List<String> names,
                                 Map<String,String> groups) throws IOException {
        output.write(String.join("\t", ids));
        for (String name : names) output.write("\t" + name + suffix);
        output.write('\n');
        output.write(String.join("\t", java.util.Collections.nCopies(ids.size(), "na")));
        for (String name : names) output.write("\t" + groups.get(name));
        output.write('\n');
    }

    private static void writeReports(Path input, Map<String,String> groups, Path dir, Map<String,Object> manifest,
                                     List<String> warnings) throws IOException {
        try (var reader = FollowupSupport.textReader(input);
             var spc = Files.newBufferedWriter(dir.resolve("reprint.spc.tsv"));
             var intensity = Files.newBufferedWriter(dir.resolve("reprint.int.tsv"))) {
            List<String> header = header(reader.readLine());
            int id = column(header, "Protein ID"), gene = column(header, "Gene"), length = column(header, "Protein Length");
            var counts = FragPipeProteinMatrix.columns(header, FragPipeProteinMatrix.Measure.COUNT, groups.keySet());
            var intensities = FragPipeProteinMatrix.columns(header, FragPipeProteinMatrix.Measure.INTENSITY, groups.keySet());
            var names = new ArrayList<>(counts.keySet());
            headings(spc, List.of("PROTID", "GENEID", "PROTLEN"), "_SPC", names, groups);
            headings(intensity, List.of("PROTID", "GENEID"), "_INT", names, groups);
            long rows = 0, withIntensity = 0;
            String line;
            while ((line = reader.readLine()) != null) {
                rows++;
                String[] row = line.split("\t", -1);
                if (row.length != header.size() || row[id].isBlank())
                    throw new IllegalArgumentException("Malformed protein identification at data row " + rows);
                var proteinLength = FragPipeProteinMatrix.count(row[length], rows, "Protein Length");
                String pair = row[id] + "\t" + row[gene];
                spc.write(pair + "\t" + proteinLength);
                StringBuilder abundance = new StringBuilder(pair);
                boolean anyPositive = false;
                for (String name : names) {
                    var count = FragPipeProteinMatrix.count(row[counts.get(name)], rows, name);
                    spc.write("\t" + count);
                    String text = row[intensities.get(name)];
                    if (FragPipeProteinMatrix.missing(text))
                        throw new IllegalArgumentException("Missing intensity at data row " + rows + ", experiment '"
                                + name + "'. Supply measured inputs or use protein-matrix to preserve missing fields");
                    boolean positive = FragPipeProteinMatrix.validateIntensity(text, rows, name).signum() > 0;
                    abundance.append('\t').append(positive ? text : "0");
                    anyPositive |= positive;
                }
                spc.write('\n');
                if (anyPositive) {
                    intensity.write(abundance.toString());
                    intensity.write('\n');
                    withIntensity++;
                }
            }
            manifest.put("spectral_count_rows", rows);
            manifest.put("intensity_rows", withIntensity);
            manifest.put("all_zero_intensity_rows_omitted", rows - withIntensity);
            manifest.put("experiments", names);
            if (withIntensity == 0) warnings.add("The intensity report contains zero quantified protein groups. "
                    + "Inspect the source Intensity columns and the spectral-count report.");
        }
    }
}
