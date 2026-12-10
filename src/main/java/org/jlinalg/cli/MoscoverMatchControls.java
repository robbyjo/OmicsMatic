/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;
import org.apache.commons.csv.CSVFormat;
import org.jlinalg.sequence.BiostringsExonGc;

final class MoscoverMatchControls {
    private MoscoverMatchControls() {}

    private static int readControls(Path path, List<MoscoverPanelCli.Interval> intervals) throws IOException {
        int missing = 0;
        try (var in = FollowupSupport.textReader(path);
             var rows = CSVFormat.TDF.builder().setHeader().setSkipHeaderRecord(true).get().parse(in)) {
            var header = rows.getHeaderNames();
            if (new HashSet<>(header).size() != header.size()
                    || !header.containsAll(Set.of("CHR", "start", "end", "n_gain", "n_loss")))
                throw new IOException("Expected unique CHR, start, end, n_gain and n_loss columns in the mCA table");
            for (var row : rows) {
                if (!row.isConsistent()) throw new IOException("Inconsistent mCA columns at record " + row.getRecordNumber());
                String chrom = row.get("CHR");
                if (chrom.equals("chrX") || chrom.equals("chrY")) continue;
                String gain = row.get("n_gain"), loss = row.get("n_loss");
                if (gain.equals("NA") || loss.equals("NA")) { missing++; continue; }
                if (Integer.parseInt(gain) <= 10 && Integer.parseInt(loss) <= 10)
                    intervals.add(MoscoverPanelCli.interval(chrom, row.get("start"), row.get("end")));
            }
        }
        return missing;
    }

    private static void addTargets(Path path, List<MoscoverPanelCli.Interval> intervals) throws IOException {
        try (var reader = FollowupSupport.textReader(path)) {
            String line = reader.readLine();
            // The authors also distribute R write.table output with row names and a three-field header.
            boolean rowNames = "V1\tV2\tV3".equals(line);
            if (rowNames) line = reader.readLine();
            while (line != null) {
                String[] f = line.split("\t", -1);
                int i = rowNames ? 1 : 0;
                if (f.length != i + 3 || !f[i].equals("chrY"))
                    throw new IOException("Supply a three-column chrY BED or the tagged R row-name table");
                intervals.add(MoscoverPanelCli.interval(f[i], f[i+1], f[i+2]));
                line = reader.readLine();
            }
        }
    }

    static void match(Map<String,String> opts, Path dir, Map<String,Object> manifest,
                      List<String> warnings) throws IOException {
        Path targets = MoscoverPanelCli.input(opts, "targets"), candidates = MoscoverPanelCli.input(opts, "candidates");
        Path fasta = MoscoverPanelCli.input(opts, "reference");
        Path fai = Path.of(opts.getOrDefault("fai", fasta + ".fai"));
        if (!Files.isRegularFile(fai)) throw new VariantScoreAnalysis.Unavailable("Supply its FASTA index with --fai: " + fai);
        var intervals = new ArrayList<MoscoverPanelCli.Interval>();
        int missing = readControls(candidates, intervals), controls = intervals.size();
        addTargets(targets, intervals);
        int n = intervals.size();
        if (controls == 0 || controls == n) throw new IOException("Require both eligible autosomal controls and Y targets");

        Path ranges = dir.resolve("ranges.tsv"), gc = dir.resolve("gc.tsv");
        try (var out = Files.newBufferedWriter(ranges)) {
            out.write(BiostringsExonGc.RANGES + "\n");
            for (var locus : intervals) out.write(locus.bed() + "\n");
        }
        try (var in = Files.newBufferedReader(ranges); var out = Files.newBufferedWriter(gc)) {
            var summary = BiostringsExonGc.summarize(fasta, fai, in, out);
            if (summary.noCanonicalBases() != 0) throw new IOException("Found targets with no canonical bases. Check FASTA assembly and the design");
        }
        Files.delete(ranges);
        var x = new double[n][2];
        int[] treated = new int[n];
        Arrays.fill(treated, controls, n, 1);
        try (var in = Files.newBufferedReader(gc)) {
            String[] header = in.readLine().split("\t");
            int rounded = Arrays.asList(header).indexOf("gc_rounded");
            for (int i = 0; i < n; i++) {
                x[i][0] = Double.parseDouble(in.readLine().split("\t")[rounded]);
                x[i][1] = intervals.get(i).end() - intervals.get(i).start();
            }
        }
        var fit = MatchItPropensity.fit(x, treated, warnings);
        var matches = MatchItNearest.match(x, treated, fit.distance(), 100, "largest", "control", Map.of(0,0.01,1,5.0), true);
        if (matches.retainedTreated() == 0) throw new IOException("No matched Y targets. Check overlap of GC and length with eligible controls");
        try (var regions = Files.newBufferedWriter(dir.resolve("regions.bed"));
             var groups = Files.newBufferedWriter(dir.resolve("groups.bed"));
             var all = VariantScoreAnalysis.output(dir, "matching.tsv", "CHR", "start", "end", "chrY", "GC", "length", "distance", "discarded", "subclass")) {
            for (int i = 0; i < n; i++) {
                var locus = intervals.get(i);
                int subclass = matches.subclass()[i];
                all.printRecord(locus.chrom(), locus.start(), locus.end(), treated[i], x[i][0], (int)x[i][1],
                        fit.distance()[i], matches.discarded()[i], subclass == 0 ? "NA" : Integer.toString(subclass));
                if (subclass == 0) continue;
                regions.write(locus.bed() + "\n");
                groups.write(locus.bed() + "\t" + treated[i] + "\t" + subclass + "\n");
            }
        }
        if (matches.retainedControls() < 100L * (n - controls))
            warnings.add("Some Y targets received fewer than 100 controls. Inspect matching.tsv and group sizes before using this design.");
        manifest.put("mca_eligible_controls", controls);
        manifest.put("controls_with_missing_mca_counts", missing);
        manifest.put("input_y_targets", n - controls);
        manifest.put("matched_y_targets", matches.retainedTreated());
        manifest.put("matched_controls", matches.retainedControls());
        manifest.put("targets_sha256", FollowupSupport.hash(targets));
        manifest.put("candidates_sha256", FollowupSupport.hash(candidates));
        manifest.put("reference_sha256", FollowupSupport.hash(fasta));
        manifest.put("fai_sha256", FollowupSupport.hash(fai));
    }
}
