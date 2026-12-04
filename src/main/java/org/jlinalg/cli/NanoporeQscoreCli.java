/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.math.BigDecimal;
import java.nio.file.*;
import java.util.*;
import org.jlinalg.sequence.FastqIO;

import static org.jlinalg.cli.FollowupSupport.*;

/** Select already-basecalled reads by the quality reported in their sequencing summary. */
final class NanoporeQscoreCli {
    static final String HELP = """
            nanopore-qscore --summary sequencing_summary.txt[.gz] --min-q 7
                            --comparison ge|gt [--fastq READS.fastq[.gz] | --fastq-list PATHS.txt]
                            [--fastq-coverage complete|subset] --out NEW_DIR
            ge keeps scores equal to the cutoff. gt requires a strictly higher score.
            Lists contain one FASTQ path per line, relative to the list file.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help")) { out.print(HELP); return 0; }
        try {
            var options = options(args, Set.of("summary", "min-q", "comparison", "fastq", "fastq-list", "fastq-coverage", "out"));
            BigDecimal cutoff = score(required(options, "min-q"), "--min-q");
            String comparison = required(options, "comparison");
            if (!Set.of("gt", "ge").contains(comparison)) throw new IOException("--comparison requires ge or gt");
            if (options.containsKey("fastq") && options.containsKey("fastq-list"))
                throw new IOException("Choose one of --fastq and --fastq-list");
            String coverage = options.getOrDefault("fastq-coverage", "complete");
            if (!Set.of("complete", "subset").contains(coverage)) throw new IOException("--fastq-coverage requires complete or subset");
            if (options.containsKey("fastq-coverage") && !options.containsKey("fastq") && !options.containsKey("fastq-list"))
                throw new IOException("--fastq-coverage requires FASTQ input");
            transaction(options, "nanopore-qscore", (dir, manifest) -> {
                Path summary = Path.of(required(options, "summary")).toRealPath();
                Map<Path,String> hashes = new LinkedHashMap<>();
                hashes.put(summary, hash(summary));
                Set<Path> files = fastqs(options, hashes);
                Map<String,Decision> reads = new HashMap<>();
                Counts counts = split(summary, cutoff, comparison.equals("ge"), dir, reads);
                long written = 0, seen = 0;
                if (!files.isEmpty()) {
                    try (var writer = new FastqIO.Writer(dir.resolve("selected.fastq.gz"))) {
                        for (Path file : files) {
                            try (var reader = new FastqIO.Reader(file)) {
                                for (FastqIO.Read read; (read = reader.next()) != null; ) {
                                    String id = read.header().substring(1).split("\\s+", 2)[0];
                                    Decision d = reads.remove(id);
                                    if (d == null) throw new IOException("Unknown or repeated FASTQ read ID " + id + " in " + file);
                                    if (d.length != read.sequence().length()) throw new IOException("FASTQ length differs for " + id);
                                    seen++;
                                    if (d.selected) { writer.write(read); written++; }
                                }
                            }
                        }
                    }
                    if (coverage.equals("complete") && !reads.isEmpty())
                        throw new IOException(reads.size() + " summary reads absent from FASTQ. Supply all shards or request --fastq-coverage subset");
                }
                RegenieRuntime.verify(hashes);
                Map<String,String> inputs = new LinkedHashMap<>();
                hashes.forEach((path,digest) -> inputs.put(path.toString(),digest));
                manifest.put("input_sha256", inputs);
                try (var writer = Files.newBufferedWriter(dir.resolve("counts.tsv"))) {
                    writer.write("summary_reads\tselected_reads\trejected_reads\tselected_bases\trejected_bases\tat_cutoff\tfastq_reads_examined\tfastq_reads_written\n");
                    row(writer, new String[]{Long.toString(counts.kept + counts.rejected), Long.toString(counts.kept),
                            Long.toString(counts.rejected), Long.toString(counts.keptBases), Long.toString(counts.rejectedBases),
                            Long.toString(counts.equal), files.isEmpty() ? "NA" : Long.toString(seen), files.isEmpty() ? "NA" : Long.toString(written)});
                }
            });
            out.println("Read selection written to " + options.get("out"));
            return 0;
        } catch (Exception failure) {
            err.println("ERROR. " + failure.getMessage() + "\nCheck the summary fields, cutoff, FASTQ coverage and output path. See nanopore-qscore --help.");
            return 2;
        }
    }

    private static Set<Path> fastqs(Map<String,String> options, Map<Path,String> hashes) throws IOException {
        Set<Path> paths = new LinkedHashSet<>();
        if (options.containsKey("fastq")) paths.add(Path.of(required(options, "fastq")).toRealPath());
        if (options.containsKey("fastq-list")) {
            Path list = Path.of(required(options, "fastq-list")).toRealPath();
            hashes.put(list, hash(list));
            for (String line : Files.readAllLines(list)) {
                if (line.isBlank()) throw new IOException("Empty FASTQ path in " + list);
                Path file = list.getParent().resolve(line).toRealPath();
                if (!paths.add(file)) throw new IOException("Repeated FASTQ path " + file);
            }
            if (paths.isEmpty()) throw new IOException("Empty FASTQ list " + list);
        }
        for (Path file : paths) hashes.put(file, hash(file));
        return paths;
    }

    private record Decision(boolean selected, long length) { }
    private static final class Counts { long kept, rejected, keptBases, rejectedBases, equal; }

    private static Counts split(Path file, BigDecimal cutoff, boolean inclusive, Path dir,
                                Map<String,Decision> reads) throws IOException {
        Counts totals = new Counts();
        try (var in = FollowupSupport.textReader(file);
             var selected = Files.newBufferedWriter(dir.resolve("selected.tsv"));
             var rejected = Files.newBufferedWriter(dir.resolve("rejected.tsv"))) {
            String header = in.readLine();
            if (header == null) throw new IOException("Missing sequencing summary header");
            List<String> columns = Arrays.asList(header.split("\t", -1));
            int id = columns.indexOf("read_id"), q = columns.indexOf("mean_qscore_template"), length = columns.indexOf("sequence_length_template");
            if (Math.min(id, Math.min(q, length)) < 0 || new HashSet<>(columns).size() != columns.size())
                throw new IOException("Expected unique columns including read_id, sequence_length_template and mean_qscore_template");
            selected.write(header + "\n"); rejected.write(header + "\n");
            String line;
            long number = 1;
            while ((line = in.readLine()) != null) {
                number++;
                String[] fields = line.split("\t", -1);
                if (fields.length != columns.size()) throw new IOException("Invalid summary width at line " + number);
                String key = fields[id];
                if (key.isBlank() || key.chars().anyMatch(Character::isWhitespace)) throw new IOException("Invalid read ID at line " + number);
                long bases;
                try { bases = Long.parseLong(fields[length]); }
                catch (NumberFormatException ex) { throw new IOException("Invalid sequence length for " + key); }
                if (bases < 0) throw new IOException("Negative sequence length for " + key);
                int cmp = score(fields[q], key).compareTo(cutoff);
                if (cmp == 0) totals.equal++;
                boolean keep = cmp > 0 || (inclusive && cmp == 0);
                if (reads.putIfAbsent(key, new Decision(keep, bases)) != null) throw new IOException("Repeated summary read ID " + key);
                if (keep) {
                    selected.write(line + "\n"); totals.kept++; totals.keptBases = Math.addExact(totals.keptBases, bases);
                } else {
                    rejected.write(line + "\n"); totals.rejected++; totals.rejectedBases = Math.addExact(totals.rejectedBases, bases);
                }
            }
        }
        return totals;
    }

    private static BigDecimal score(String text, String location) throws IOException {
        try {
            BigDecimal value = new BigDecimal(text);
            if (value.signum() >= 0) return value;
        } catch (NumberFormatException ignored) { }
        throw new IOException("Expected a finite nonnegative read Q score for " + location + ", found " + text);
    }
}
