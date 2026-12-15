/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedReader;
import java.io.BufferedWriter;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.sql.SQLException;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.Map;
import java.util.Set;

/** Full-file per-sample ShortRead FastqQA tables for human sequencing quality assessment. */
final class ShortreadNative {
    private static final String BASES = "ACGTMRWSYKVHDBN-+";
    private static final int PRINTABLE = 95;
    private static final int AUTO_READS = 10_000;
    private static final char[] SORT_CODES = new char[128];
    private static final int[] BASE_CODES = new int[128];
    static {
        Arrays.fill(BASE_CODES, -1);
        for (int i = 0; i < BASES.length(); i++) {
            char b = BASES.charAt(i);
            for (char ch : new char[]{b, Character.toLowerCase(b)}) {
                BASE_CODES[ch] = i;
                SORT_CODES[ch] = (char) ('A' + ShortreadNativeSequences.SORT_ALPHABET.indexOf(b));
            }
        }
        BASE_CODES['.'] = BASE_CODES['-'];
        SORT_CODES['.'] = SORT_CODES['-'];
    }

    private final List<long[]> cycles = new ArrayList<>();
    private final long[] baseCounts = new long[5];
    private final long[] qualityCounts = new long[PRINTABLE];
    private final ShortreadNativeDensity density = new ShortreadNativeDensity();
    private final List<ReadScore> pending = new ArrayList<>();
    private final String mode;
    private int low = 127, high = 0, offset;
    private long reads, empty;

    private record ReadScore(long raw, int length) { }

    private ShortreadNative(String mode) throws IOException {
        this.mode = mode;
        offset = switch (mode) {
            case "auto" -> 0;
            case "phred" -> 33;
            case "solexa" -> 64;
            default -> throw new IOException("Use auto, phred or solexa for --quality-type");
        };
    }

    static Set<String> options(String op) {
        return Set.of("input", "sample-name", "quality-type");
    }

    static void run(String op, Map<String,String> options, Path dir, Map<String,Object> manifest,
                    List<String> warnings) throws Exception {
        if (!op.equals("qa")) throw new IOException("Use shortread qa for native FASTQ assessment");
        Path file = GgdistData.file(options, "input", manifest);
        String lane = options.getOrDefault("sample-name", file.getFileName().toString());
        if (lane.isBlank() || lane.chars().anyMatch(c -> c == '\t' || c == '\r' || c == '\n'))
            throw new IOException("Use a nonempty single-line --sample-name without tabs");
        ShortreadNative qa = new ShortreadNative(options.getOrDefault("quality-type", "auto"));
        try (BufferedReader reader = GwasE2gTsv.open(file);
             ShortreadNativeSequences sequences = new ShortreadNativeSequences(dir, 100_000)) {
            qa.scan(reader, sequences);
            qa.write(dir, lane, sequences.summarize());
        }
        if (!FollowupSupport.hash(file).equals(manifest.get("input_sha256")))
            throw new IOException("FASTQ changed during QA; rerun on a stable copy");
        manifest.put("lane", lane);
        manifest.put("quality_type", qa.offset == 33 ? "FastqQuality" : "SFastqQuality");
        manifest.put("quality_type_request", qa.mode);
        manifest.put("reads", qa.reads);
        manifest.put("cycles", qa.cycles.size());
        manifest.put("sampling", "all records; ShortRead qa(sample=FALSE)");
        warnings.add("FASTQ supplies total reads. Filtered and aligned counts and adapter contamination are NA in default ShortRead FASTQ QA.");
    }

    private void scan(BufferedReader reader, ShortreadNativeSequences sequences) throws IOException, SQLException {
        for (String id; (id = reader.readLine()) != null;) {
            String sequence = reader.readLine();
            String separator = reader.readLine();
            String rawQuality = reader.readLine();
            if (sequence == null || separator == null || rawQuality == null)
                throw bad("incomplete four-line FASTQ record");
            if (id.isBlank()) throw bad("empty FASTQ identifier line");
            // readFastq strips trailing ASCII whitespace and disregards the separator text.
            sequence = sequence.stripTrailing();
            rawQuality = rawQuality.stripTrailing();
            if (sequence.length() != rawQuality.length())
                throw bad("sequence and quality widths differ");
            add(sequence, rawQuality, sequences);
        }
        if (reads == 0) throw new IOException("FASTQ has no records; supply a nonempty per-sample FASTQ file");
        if (empty > 0 && reads > 1)
            throw new IOException("An empty read makes the ShortRead read-average density undefined; remove or correct empty reads");
        if (offset == 0) decideOffset();
    }

    private IOException bad(String message) {
        return new IOException("FASTQ record " + (reads + 1) + ": " + message);
    }

    private void add(String sequence, String quality, ShortreadNativeSequences sequences) throws IOException, SQLException {
        int length = sequence.length();
        while (cycles.size() < length) cycles.add(new long[BASES.length() + PRINTABLE]);
        char[] encoded = new char[length];
        long raw = 0;
        for (int i = 0; i < length; i++) {
            char b = sequence.charAt(i);
            int q = quality.charAt(i);
            if (b >= BASE_CODES.length || BASE_CODES[b] < 0)
                throw bad("unknown DNA base at cycle " + (i + 1) + "; use IUPAC DNA");
            if (q < 32 || q > 126)
                throw bad("quality outside printable ASCII at cycle " + (i + 1));
            int base = BASE_CODES[b];
            encoded[i] = SORT_CODES[b];
            baseCounts[Math.min(base, 4)]++;
            qualityCounts[q - 32]++;
            long[] cycle = cycles.get(i);
            cycle[base]++;
            cycle[BASES.length() + q - 32]++;
            raw += q;
            if (offset == 0) {
                low = Math.min(low, q);
                high = Math.max(high, q);
            }
        }
        sequences.add(new String(encoded));
        reads++;
        if (length == 0) empty++;
        if (offset == 0) {
            pending.add(new ReadScore(raw, length));
            if (reads == AUTO_READS) decideOffset();
        } else density.add(raw - (long) offset * length, length);
    }

    private void decideOffset() {
        offset = low > ':' && high > 'J' ? 64 : 33;
        for (ReadScore score : pending) density.add(score.raw - (long) offset * score.length, score.length);
        pending.clear();
    }

    private static void row(BufferedWriter out, Object... fields) throws IOException {
        for (int i = 0; i < fields.length; i++) {
            if (i > 0) out.write('\t');
            out.write(fields[i].toString());
        }
        out.write('\n');
    }

    private static void small(Path dir, String name, String header, Object... fields) throws IOException {
        try (BufferedWriter out = Files.newBufferedWriter(dir.resolve(name + ".tsv"))) {
            out.write(header);
            out.write('\n');
            if (fields.length > 0) row(out, fields);
        }
    }

    private void write(Path dir, String lane, ShortreadNativeSequences.Summary seq) throws IOException {
        small(dir,"read-counts","lane\tread\tfilter\taligned", lane,reads,"NA","NA");
        small(dir,"base-calls","lane\tA\tC\tG\tT\tN", lane,baseCounts[0],baseCounts[1],baseCounts[2],baseCounts[3],baseCounts[4]);
        small(dir,"align-quality","score\tcount\tlane","NA","NA",lane);
        small(dir,"adapter-contamination","lane\tcontamination",lane,"NA");
        small(dir,"per-tile-read-counts","count\ttype\ttile\tlane");
        small(dir,"per-tile-quality","score\ttype\ttile\tlane");
        try (BufferedWriter out = Files.newBufferedWriter(dir.resolve("read-quality-score.tsv"))) {
            row(out,"quality","density","lane","type");
            for (var point : density.estimate())
                row(out, Double.isNaN(point.quality()) ? "NA" : point.quality(),
                        Double.isNaN(point.density()) ? "NA" : point.density(), lane,"read");
        }
        try (BufferedWriter out = Files.newBufferedWriter(dir.resolve("base-quality.tsv"))) {
            row(out,"score","count","lane");
            for (int q = 0; q < PRINTABLE; q++) row(out,(char)(32 + q),qualityCounts[q],lane);
        }
        try (BufferedWriter out = Files.newBufferedWriter(dir.resolve("frequent-sequences.tsv"))) {
            row(out,"sequence","count","type","lane");
            for (var hit : seq.top()) row(out,hit.sequence(),hit.count(),"read",lane);
        }
        try (BufferedWriter out = Files.newBufferedWriter(dir.resolve("sequence-distribution.tsv"))) {
            row(out,"nOccurrences","nReads","type","lane");
            for (var entry : seq.distribution().entrySet()) row(out,entry.getKey(),entry.getValue(),"read",lane);
        }
        try (BufferedWriter bases = Files.newBufferedWriter(dir.resolve("per-cycle-base-calls.tsv"));
             BufferedWriter quality = Files.newBufferedWriter(dir.resolve("per-cycle-quality.tsv"))) {
            row(bases,"Cycle","Base","Count","lane");
            row(quality,"Cycle","Quality","Score","Count","lane");
            for (int i = 0; i < cycles.size(); i++) {
                long[] cycle = cycles.get(i);
                for (int b = 0; b < BASES.length(); b++)
                    if (cycle[b] > 0) row(bases,i + 1,BASES.charAt(b),cycle[b],lane);
                for (int q = 0; q < PRINTABLE; q++)
                    if (cycle[BASES.length() + q] > 0)
                        row(quality,i + 1,(char)(q + 32),q + 32 - offset,cycle[BASES.length() + q],lane);
            }
        }
    }
}
