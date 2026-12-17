/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import org.jlinalg.sequence.FastqIO;

/** Read quality decisions for NanoFilt 2.8.0. */
final class NanoFiltFilter {
    private NanoFiltFilter() {}

    record Settings(int minLength, long maxLength, int minQuality, double minGC, double maxGC,
                    int head, int tail, String readtype) {
        static Settings parse(Map<String,String> options) {
            var s = new Settings(integer(options,"length",1), Long.parseLong(options.getOrDefault("maxlength","1000000000000")),
                    integer(options,"quality",0), FollowupSupport.number(options,"minGC",0),
                    FollowupSupport.number(options,"maxGC",1), integer(options,"headcrop",0),
                    integer(options,"tailcrop",0), options.getOrDefault("readtype","1D"));
            if (s.maxLength < s.minLength) throw new IllegalArgumentException("Require --maxlength >= --length");
            if (s.minGC < 0 || s.maxGC > 1 || s.minGC > s.maxGC)
                throw new IllegalArgumentException("Require 0 <= --minGC <= --maxGC <= 1");
            if (!Set.of("1D","2D","1D2").contains(s.readtype))
                throw new IllegalArgumentException("Choose --readtype 1D, 2D or 1D2");
            if (options.containsKey("readtype") && !options.containsKey("summary"))
                throw new IllegalArgumentException("Supply --summary with --readtype");
            return s;
        }

        private static int integer(Map<String,String> options, String key, int minimum) {
            return FollowupSupport.integer(options, key, minimum, minimum, Integer.MAX_VALUE);
        }
        boolean checkGC() { return minGC != 0 || maxGC != 1; }
    }

    private static final double[] ERROR = new double[94];
    static {
        for (int q = 0; q < ERROR.length; q++) ERROR[q] = Math.pow(10.0, q / -10.0);
    }

    // Match the compensated sum in the pinned CPython build and the release's
    // two-log evaluation order. Direct log10 or rounding can change cutoff ties.
    static double score(String quality) {
        if (quality.isEmpty()) return 0;
        double hi = 0, lo = 0;
        for (int i = 0; i < quality.length(); i++) {
            double x = ERROR[quality.charAt(i)-33];
            double sum = hi+x;
            lo += hi >= x ? (hi-sum)+x : (x-sum)+hi;
            hi = sum;
        }
        return -10 * (Math.log((hi+lo)/quality.length()) / Math.log(10.0));
    }

    private static double gc(String sequence) throws IOException {
        if (sequence.isEmpty()) throw new IOException("Cannot assess GC for an empty record");
        int count = 0;
        for (int i = 0; i < sequence.length(); i++) {
            switch (sequence.charAt(i)) {
                case 'C', 'c', 'G', 'g' -> count++;
            }
        }
        return (double) count / sequence.length();
    }

    private static Map<String,Double> scores(Path file, Settings s, List<String> warnings) throws IOException {
        String column = s.readtype.equals("1D") ? "mean_qscore_template" : "mean_qscore_2d";
        var data = new HashMap<String,Double>();
        long duplicates = 0, missing = 0;
        try (var table = AnalysisFileSupport.open(file, "read_id", column)) {
            for (var row : table) {
                if (!row.isConsistent()) throw new IOException("Uneven summary fields at row "+row.getRecordNumber());
                String id = row.get("read_id"), raw = row.get(column).trim();
                if (id.isBlank() || id.chars().anyMatch(Character::isWhitespace))
                    throw new IOException("Use a nonempty single-token read_id at summary row "+row.getRecordNumber());
                double value;
                if (Set.of("","NA","NaN","nan","N/A","null").contains(raw)) {
                    value = Double.NaN;
                    missing++;
                } else {
                    try {
                        value = Double.parseDouble(raw);
                    } catch (NumberFormatException ex) {
                        throw new IOException("Nonnumeric "+column+" at summary row "+row.getRecordNumber(), ex);
                    }
                    if (!Double.isFinite(value)) throw new IOException("Invalid "+column+" at summary row "+row.getRecordNumber());
                }
                if (data.put(id,value) != null) duplicates++;
            }
        } catch (java.io.UncheckedIOException e) {
            throw e.getCause();
        }
        if (duplicates != 0) warnings.add(duplicates+" duplicate summary rows. The last score per read_id wins. Verify the identifiers.");
        if (missing != 0) warnings.add(missing+" missing summary scores. A missing value fails quality. Only absent IDs use fallback.");
        if (s.checkGC()) warnings.add("GC limits are ignored in summary mode by NanoFilt 2.8.0. Review the chosen mode.");
        if (s.head != 0 || s.tail != 0) warnings.add("Summary mode checks original length before cropping. Check output_length in decisions.tsv.");
        return data;
    }

    private static String id(String header) {
        int i = 1;
        while (i < header.length() && !Character.isWhitespace(header.charAt(i))) i++;
        return header.substring(1,i);
    }

    static long process(Settings s, Path input, Path summary, Path dest, List<String> warnings) throws IOException {
        var byId = summary == null ? null : scores(summary, s, warnings);
        long n = 0, kept = 0, shortOrLong = 0, low = 0, outsideGC = 0;
        long fallback = 0, empty = 0, near = 0, emptyOut = 0, bases = 0, written = 0;
        long minInput = s.minLength + (byId == null ? (long)s.head+s.tail : 0);
        try (var reader = new FastqIO.Reader(input);
             var writer = new FastqIO.Writer(dest.resolve("filtered.fastq"));
             var audit = Files.newBufferedWriter(dest.resolve("decisions.tsv"))) {
            audit.write("row\tread_id\tlength\tquality_source\tmean_qscore\tpass_length\tpass_quality\tpass_gc\tkept\toutput_length\n");
            for (FastqIO.Read read; (read = reader.next()) != null;) {
                n++;
                String name = id(read.header());
                int length = read.sequence().length();
                bases += length;
                if (length == 0) empty++;
                Double recorded = byId == null ? null : byId.get(name);
                String source = byId == null ? "fastq" : recorded != null ? "summary" : "fallback";
                if (byId != null && recorded == null) fallback++;
                double quality = recorded == null ? score(read.quality()) : recorded;
                if (recorded == null && s.minQuality > 0 && quality != s.minQuality
                        && Math.abs(quality-s.minQuality) <= 4*Math.ulp((double)s.minQuality)) near++;

                boolean lengthOK = length >= minInput && length <= s.maxLength;
                boolean qualityOK = quality >= s.minQuality;
                boolean gcOK = true;
                if (byId == null && s.checkGC()) {
                    double fraction = gc(read.sequence());
                    gcOK = fraction >= s.minGC && fraction <= s.maxGC;
                }
                if (!lengthOK) shortOrLong++;
                if (!qualityOK) low++;
                if (!gcOK) outsideGC++;
                boolean keep = lengthOK && qualityOK && gcOK;
                int size = 0;
                if (keep) {
                    int start = Math.min(length,s.head);
                    int end = Math.max(start,length-s.tail);
                    size = end-start;
                    if (size == 0) emptyOut++;
                    writer.write(new FastqIO.Read(read.header(),read.sequence().substring(start,end),
                            read.quality().substring(start,end)));
                    kept++;
                    written += size;
                }
                audit.write(n+"\t"+name+"\t"+length+"\t"+source+"\t"+quality+"\t"+lengthOK+"\t"+qualityOK
                        +"\t"+gcOK+"\t"+keep+"\t"+size+"\n");
            }
        }
        if (n == 0) throw new IOException("No FASTQ records");
        if (fallback > 0) warnings.add(fallback+" input records lacked a summary ID match. Used FASTQ quality as fallback. Check read_id spelling.");
        if (near > 0) warnings.add(near+" computed scores are within four floating-point steps of the cutoff. "
                +"Review mean_qscore in decisions.tsv. No rounding or tolerance was applied.");
        if (empty > 0) warnings.add(empty+" empty input records. Review read lengths.");
        if (emptyOut > 0) warnings.add(emptyOut+" retained reads became empty after cropping. Review crop sizes before use.");
        Files.writeString(dest.resolve("summary.tsv"),
                "input_records\toutput_records\tinput_bases\toutput_bases\tfailed_length\tfailed_quality\tfailed_gc\tfallback_reads\n"
                +n+"\t"+kept+"\t"+bases+"\t"+written+"\t"+shortOrLong+"\t"+low+"\t"+outsideGC+"\t"+fallback+"\n");
        return kept;
    }
}
