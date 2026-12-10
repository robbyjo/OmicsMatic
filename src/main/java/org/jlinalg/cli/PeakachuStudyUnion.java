/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedWriter;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Comparator;
import java.util.HashMap;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.TreeSet;
import java.util.regex.Pattern;

/** Combine ordered caller-specific BEDPE files using the published 4D Nucleome study rule. */
final class PeakachuStudyUnion {
    static final String HELP = """
            peakachu study-union --manifest SOURCES.tsv --out NEW
              The manifest has columns platform and bedpe, separated by a tab. Order determines
              which loop represents a group. Relative BEDPE paths resolve beside the manifest.
              Supply cis loops in one assembly with BED start/end coordinates. Additional columns
              are ignored. Output union.bedpe contains both anchors and sorted platform labels.
            """;

    private static final Pattern WHITESPACE = Pattern.compile("\\s+");
    private static final Comparator<Loop> ORDER = Comparator.comparing(Loop::chrom)
            .thenComparingLong(Loop::start1).thenComparingLong(Loop::end1)
            .thenComparingLong(Loop::start2).thenComparingLong(Loop::end2);

    private PeakachuStudyUnion() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args.length == 1 && Set.of("help", "-h", "--help").contains(args[0])) {
            out.print(HELP);
            return 0;
        }
        try {
            var options = FollowupSupport.options(args, Set.of("manifest", "out"));
            return VariantScoreAnalysis.execute("peakachu", "study-union", options, out, err,
                    (dir, metadata, warnings) -> {
                        Path manifest = Path.of(FollowupSupport.required(options, "manifest")).toAbsolutePath().normalize();
                        String manifestHash = FollowupSupport.hash(manifest);
                        List<Source> sources = readSources(manifest);
                        if (!manifestHash.equals(FollowupSupport.hash(manifest))) {
                            throw new IOException("Source manifest changed during the run");
                        }
                        List<LabeledLoop> union = combine(sources);
                        try (BufferedWriter writer = Files.newBufferedWriter(dir.resolve("union.bedpe"), StandardCharsets.UTF_8)) {
                            for (LabeledLoop result : union) {
                                Loop loop = result.loop();
                                writer.write(String.join("\t", loop.chrom(), Long.toString(loop.start1()),
                                        Long.toString(loop.end1()), loop.chrom(), Long.toString(loop.start2()),
                                        Long.toString(loop.end2()), result.labels()));
                                writer.write('\n');
                            }
                        }
                        metadata.put("source_manifest_sha256", manifestHash);
                        metadata.put("ordered_sources", sources.stream().map(Source::provenance).toList());
                        metadata.put("union_loops", union.size());
                        if (union.isEmpty()) warnings.add("No eligible nuclear loops were supplied. Check your input calls and assembly.");
                    });
        } catch (Exception ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See peakachu study-union --help.");
            return 2;
        }
    }

    private record Loop(String chrom, long start1, long end1, long start2, long end2) {
        long first() { return start1 + (end1 - start1) / 2; }
        long second() { return start2 + (end2 - start2) / 2; }
    }

    private record LabeledLoop(Loop loop, String labels) {}

    private record Source(String label, List<Loop> rows, Map<String, List<Loop>> index,
                          Map<String, Object> provenance) {}

    private static List<Source> readSources(Path manifest) throws IOException {
        List<Source> sources = new ArrayList<>();
        try (var reader = FollowupSupport.textReader(manifest)) {
            if (!"platform\tbedpe".equals(reader.readLine())) {
                throw new IOException("Provide a tab-delimited source manifest with header platform and bedpe");
            }
            String line;
            int lineNumber = 1;
            while ((line = reader.readLine()) != null) {
                lineNumber++;
                String[] fields = line.split("\t", -1);
                if (fields.length != 2 || fields[0].isBlank() || fields[0].contains(",") || fields[1].isBlank()) {
                    throw new IOException("Invalid label or BEDPE path at manifest line " + lineNumber);
                }
                Path file = manifest.getParent().resolve(fields[1]).normalize();
                sources.add(readBedpe(fields[0], file));
            }
        }
        if (sources.isEmpty()) throw new IOException("Add at least one BEDPE file to the manifest");
        return sources;
    }

    private static Source readBedpe(String label, Path file) throws IOException {
        String hash = FollowupSupport.hash(file);
        List<Loop> rows = new ArrayList<>();
        Map<String, List<Loop>> index = new HashMap<>();
        long skippedMitochondrial = 0;
        try (var reader = FollowupSupport.textReader(file)) {
            String line;
            long lineNumber = 0;
            while ((line = reader.readLine()) != null) {
                lineNumber++;
                String[] fields = WHITESPACE.split(line.strip(), 7);
                if (fields[0].equals("chrM")) {
                    skippedMitochondrial++;
                    continue;
                }
                if (fields.length < 6 || !fields[0].equals(fields[3])) {
                    throw new IOException(file + " line " + lineNumber + " requires six cis BEDPE fields in one assembly");
                }
                Loop loop;
                try {
                    loop = new Loop(fields[0], Long.parseLong(fields[1]), Long.parseLong(fields[2]),
                            Long.parseLong(fields[4]), Long.parseLong(fields[5]));
                } catch (NumberFormatException ex) {
                    throw new IOException(file + " line " + lineNumber + " has a noninteger BEDPE coordinate", ex);
                }
                if (loop.start1() < 0 || loop.end1() <= loop.start1()
                        || loop.start2() < 0 || loop.end2() <= loop.start2()) {
                    throw new IOException(file + " line " + lineNumber + " requires nonnegative starts and ends greater than starts");
                }
                rows.add(loop);
                index.computeIfAbsent(loop.chrom(), unused -> new ArrayList<>()).add(loop);
            }
        }
        if (!hash.equals(FollowupSupport.hash(file))) throw new IOException("BEDPE changed during the run: " + file);
        for (List<Loop> chrom : index.values()) chrom.sort(Comparator.comparingLong(Loop::first));
        return new Source(label, rows, index, Map.of("platform", label, "path", file.toString(),
                "sha256", hash, "eligible_rows", rows.size(), "chrM_skipped", skippedMitochondrial));
    }

    private static List<LabeledLoop> combine(List<Source> sources) {
        Set<Loop> consumed = new HashSet<>();
        List<LabeledLoop> representatives = new ArrayList<>();
        for (Source source : sources) {
            for (Loop seed : source.rows()) {
                if (!consumed.add(seed)) continue;
                Set<String> labels = new TreeSet<>();
                labels.add(source.label());
                long radius = Math.min(15000L, Math.abs(seed.second() - seed.first()) / 5);
                for (Source other : sources) {
                    if (other == source) continue;
                    List<Loop> candidates = other.index().get(seed.chrom());
                    if (candidates == null) continue;
                    int index = firstAtOrBeyond(candidates, seed.first() - radius);
                    while (index < candidates.size()) {
                        Loop candidate = candidates.get(index++);
                        if (candidate.first() - seed.first() > radius) break;
                        if (Math.abs(candidate.second() - seed.second()) <= radius) {
                            // Already consumed calls still supply evidence for later representatives.
                            labels.add(other.label());
                            consumed.add(candidate);
                        }
                    }
                }
                representatives.add(new LabeledLoop(seed, String.join(",", labels)));
            }
        }
        representatives.sort(Comparator.comparing(LabeledLoop::loop, ORDER));
        return representatives;
    }

    private static int firstAtOrBeyond(List<Loop> sorted, long position) {
        int low = 0;
        int high = sorted.size();
        while (low < high) {
            int mid = low + (high - low) / 2;
            if (sorted.get(mid).first() < position) low = mid + 1;
            else high = mid;
        }
        return low;
    }
}
