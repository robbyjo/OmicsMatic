/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.SAMSequenceDictionary;
import htsjdk.samtools.SamInputResource;
import htsjdk.samtools.SamReader;
import htsjdk.samtools.SamReaderFactory;
import htsjdk.samtools.ValidationStringency;
import htsjdk.samtools.util.BlockCompressedInputStream;
import java.io.BufferedInputStream;
import java.io.BufferedReader;
import java.io.BufferedWriter;
import java.io.IOException;
import java.io.InputStreamReader;
import java.math.BigDecimal;
import java.math.RoundingMode;
import java.nio.charset.StandardCharsets;
import java.nio.file.FileAlreadyExistsException;
import java.nio.file.Files;
import java.nio.file.LinkOption;
import java.nio.file.Path;
import java.nio.file.StandardOpenOption;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.TreeMap;
import java.util.regex.Pattern;
import java.util.zip.GZIPInputStream;

/** P020, ChIP_Zwart 0.1.2, peakcalling.snakefile rules MACS_peak_QC_PE and aggregate_FRiP_PE. */
final class ChipZwartQc {
    private static final long HG38 = 2_945_849_067L;
    private static final Pattern INTEGER = Pattern.compile("[0-9]+");
    private static final Pattern DECIMAL = Pattern.compile("[+-]?(?:[0-9]+(?:\\.[0-9]*)?|\\.[0-9]+)(?:[Ee][+-]?[0-9]+)?");
    private static final String HEADER = "sample\tcalling_mode\tn_peaks\tFRiP\tfraction_genome_coverage\n";

    private ChipZwartQc() {}

    private record Peak(String chrom, int start, int end, String rest) {}

    /** Union for any-overlap queries only. Raw peak rows retain their order and multiplicity. */
    private static final class Intervals {
        final Map<String, TreeMap<Integer, Integer>> index = new HashMap<>();

        void add(String chrom, int start, int end) {
            var spans = index.computeIfAbsent(chrom, ignored -> new TreeMap<>());
            var left = spans.floorEntry(start);
            if (left != null && left.getValue() >= start) {
                start = left.getKey();
                end = Math.max(end, left.getValue());
            }
            var right = spans.floorEntry(end);
            if (right != null) end = Math.max(end, right.getValue());
            spans.subMap(start, true, end, true).clear();
            spans.put(start, end);
        }

        boolean overlaps(String chrom, int start, int end) {
            var spans = index.get(chrom);
            if (spans == null) return false;
            var prior = spans.lowerEntry(end);
            return prior != null && prior.getValue() > start;
        }
    }

    private static int integer(String s, long line) throws IOException {
        if (INTEGER.matcher(s).matches()) {
            try { return Integer.parseInt(s); }
            catch (NumberFormatException ignored) { /* out of range */ }
        }
        throw new IOException("Expected a decimal integer from 0 to 2147483647 on BED line " + line);
    }

    private static void checkPeak(String[] f, int length, String mode, long line) throws IOException {
        if (f.length != (mode.equals("narrow") ? 10 : 9) || f[3].isBlank() || !INTEGER.matcher(f[4]).matches()
                || !(f[5].equals(".") || f[5].equals("+") || f[5].equals("-")))
            throw new IOException("Supply raw MACS " + mode + "Peak fields on line " + line);
        for (int i = 6; i <= 8; i++) {
            if (!DECIMAL.matcher(f[i]).matches() || !Double.isFinite(Double.parseDouble(f[i])))
                throw new IOException("Expected finite signal and significance fields on peak line " + line);
        }
        if (mode.equals("narrow") && !f[9].equals("-1") && integer(f[9], line) >= length)
            throw new IOException("Summit offset outside the raw peak on line " + line);
    }

    private static final class Inputs {
        final List<Peak> rows = new ArrayList<>();
        final Intervals peaks = new Intervals();
        final Intervals mask = new Intervals();
        long peakBases, blacklistRows, unknownMaskRows;

        void read(Path file, SAMSequenceDictionary dict, String mode) throws IOException {
            // A null mode denotes the BED blacklist. Accept gzip/BGZF by content.
            try (var raw = new BufferedInputStream(Files.newInputStream(file))) {
                raw.mark(2);
                boolean gzip = raw.read() == 0x1f && raw.read() == 0x8b;
                raw.reset();
                try (var in = new BufferedReader(new InputStreamReader(gzip ? new GZIPInputStream(raw) : raw,
                        StandardCharsets.UTF_8.newDecoder()))) {
                    var row = new StringBuilder();
                    long line = 1;
                    for (int ch; (ch = in.read()) != -1;) {
                        if (ch != '\n') {
                            row.append((char) ch);
                            continue;
                        }
                        if (!row.isEmpty() && row.charAt(row.length() - 1) == '\r') row.setLength(row.length() - 1);
                        add(row.toString(), line++, dict, mode);
                        row.setLength(0);
                    }
                    if (!row.isEmpty()) {
                        if (mode != null)
                            throw new IOException("The last raw peak needs a newline for the source wc -l count");
                        add(row.toString(), line, dict, null);
                    }
                }
            }
        }

        private void add(String text, long line, SAMSequenceDictionary dict, String mode) throws IOException {
            if (mode == null && (text.startsWith("#") || text.isBlank())) return;
            String[] f = text.split("\t", -1);
            if (f.length < 3 || f[0].isEmpty() || f[0].chars().anyMatch(Character::isWhitespace)
                    || text.indexOf('\0') >= 0 || text.indexOf('\r') >= 0)
                throw new IOException("Expected tab-separated BED fields on line " + line);
            int start = integer(f[1], line), end = integer(f[2], line);
            var seq = dict.getSequence(f[0]);
            boolean known = seq != null && f[0].equals(seq.getSequenceName());
            if (end <= start || (known && end > seq.getSequenceLength()))
                throw new IOException("Require 0 <= start < end within the contig on BED line " + line);
            if (mode == null) {
                blacklistRows++;
                if (known) mask.add(f[0], start, end);
                else unknownMaskRows++;
            } else {
                if (!known) throw new IOException("Peak chromosome must match the BAM @SQ name exactly on line " + line);
                checkPeak(f, end - start, mode, line);
                rows.add(new Peak(f[0], start, end, text.substring(f[0].length() + f[1].length() + f[2].length() + 2)));
                peakBases += end - start;
                peaks.add(f[0], start, end);
            }
        }
    }

    private record Counts(long records, long mapped, long hits) {}

    private static Counts count(Path bam, Path peaks, Path blacklist, String mode, Inputs data) throws IOException {
        long records = 0, mapped = 0, hits = 0;
        try {
            if (BlockCompressedInputStream.checkTermination(bam)
                    != BlockCompressedInputStream.FileTermination.HAS_TERMINATOR_BLOCK)
                throw new IOException("BAM lacks a complete BGZF terminator. Restore the full file");
            var factory = SamReaderFactory.makeDefault().validationStringency(ValidationStringency.STRICT)
                    .enable(SamReaderFactory.Option.VALIDATE_CRC_CHECKSUMS);
            try (var stream = Files.newInputStream(bam); var reader = factory.open(SamInputResource.of(stream))) {
                if (reader.type() != SamReader.Type.BAM_TYPE) throw new IOException("Supply a binary BAM");
                var dict = reader.getFileHeader().getSequenceDictionary();
                if (dict.isEmpty()) throw new IOException("Supply a BAM with a sequence dictionary");
                data.read(peaks, dict, mode);
                if (data.rows.isEmpty()) throw new IOException("No called peaks. Check the raw MACS callset before computing FRiP");
                data.read(blacklist, dict, null);
                for (var read : reader) {
                    records++;
                    if (read.getReadUnmappedFlag()) continue;
                    mapped++;
                    // samtools view -F 4 -L uses [pos, bam_endpos). D and N span the reference.
                    int start = read.getAlignmentStart() - 1;
                    long span = 0;
                    for (var el : read.getCigar().getCigarElements())
                        if (el.getOperator().consumesReferenceBases()) span += el.getLength();
                    long end = start + Math.max(span, 1);
                    if (start < 0 || end > dict.getSequence(read.getReferenceIndex()).getSequenceLength())
                        throw new IOException("Invalid mapped span on BAM record " + records);
                    if (data.peaks.overlaps(read.getReferenceName(), start, (int) end)) hits++;
                }
            }
        } catch (RuntimeException ex) {
            throw new IOException("Invalid BAM header or alignment near record " + (records + 1), ex);
        }
        if (mapped == 0)
            throw new IOException("FRiP is undefined for an empty or entirely unmapped BAM. Supply mapped reads");
        return new Counts(records, mapped, hits);
    }

    // The workflow pipes bc -l (20 truncated decimal places) into Bash printf on x86-64 Linux.
    // Round to the nearest 64-significand-bit long double before formatting decimal ties.
    private static String fraction(long n, long d, int places) {
        var decimal = BigDecimal.valueOf(n).divide(BigDecimal.valueOf(d), 20, RoundingMode.DOWN);
        if (decimal.signum() == 0) return BigDecimal.ZERO.setScale(places).toPlainString();
        var scale = BigDecimal.valueOf(2).pow(63 - Math.getExponent(decimal.doubleValue()));
        return decimal.multiply(scale).setScale(0, RoundingMode.HALF_EVEN)
                .divide(scale, places, RoundingMode.HALF_EVEN).toPlainString();
    }

    private static final class Segments {
        long count, bases;
        private void emit(BufferedWriter out, Peak peak, int start, int end) throws IOException {
            if (start >= end) return;
            if (peak.chrom.length() < 3 && !peak.chrom.equals("MT")) out.write("chr");
            out.write(peak.chrom + "\t" + start + "\t" + end + peak.rest + "\n");
            count++;
            bases += end - start;
        }

        void write(Inputs data, Path path) throws IOException {
            try (var out = Files.newBufferedWriter(path, StandardOpenOption.CREATE_NEW)) {
                for (var peak : data.rows) {
                    int start = peak.start;
                    var spans = data.mask.index.get(peak.chrom);
                    if (spans != null) {
                        var left = spans.floorEntry(start);
                        if (left != null) start = Math.max(start, left.getValue());
                        if (start >= peak.end) continue;
                        for (var m : spans.subMap(start, true, peak.end, false).entrySet()) {
                            emit(out, peak, start, m.getKey());
                            start = m.getValue();
                        }
                    }
                    emit(out, peak, start, peak.end);
                }
            }
        }
    }

    static Map<String, Long> run(Path bam, Path peaks, Path blacklist, String sample, String mode,
            Path stage, List<String> warnings) throws IOException {
        if (!"narrow".equals(mode) && !"broad".equals(mode)) throw new IOException("Select narrow or broad peaks");
        if (sample == null || sample.isBlank() || !sample.equals(sample.strip())
                || sample.chars().anyMatch(Character::isISOControl))
            throw new IOException("Supply one nonblank sample ID without surrounding whitespace or control characters");
        Path chr = stage.resolve("peaks_chr." + mode + "Peak");
        Path report = stage.resolve("all_samples_FRiP_report.tsv");
        for (var path : List.of(chr, report))
            if (Files.exists(path, LinkOption.NOFOLLOW_LINKS)) throw new FileAlreadyExistsException(path.toString());

        var data = new Inputs();
        var c = count(bam, peaks, blacklist, mode, data);
        var segments = new Segments();
        segments.write(data, chr);
        Files.writeString(report, HEADER + sample + "\t" + mode + "\t" + data.rows.size()
                + "\t" + fraction(c.hits, c.mapped, 3) + "\t" + fraction(data.peakBases, HG38, 5) + "\n",
                StandardOpenOption.CREATE_NEW);

        warnings.add("WARNING. Use the MAPQ-filtered BAM and raw MACS peaks. FRiP counts every mapped "
                + "alignment once, including duplicates and secondary records. Mates count separately. "
                + "Coverage sums raw peak lengths before subtraction using hg38 effective size " + HG38 + ".");
        if (data.blacklistRows == 0)
            warnings.add("WARNING. Empty blacklist. No bases were subtracted. Check the supplied BED.");
        if (data.unknownMaskRows > 0)
            warnings.add("WARNING. " + data.unknownMaskRows + " blacklist rows have no exact BAM contig. "
                    + "Check chromosome naming and assembly. No aliases were applied.");
        if (c.hits == 0)
            warnings.add("WARNING. No mapped alignment overlaps a raw peak. Check the sample and reference.");
        if (segments.count == 0)
            warnings.add("WARNING. The blacklist removed all peaks. The QC report still describes the raw calls.");
        if (segments.bases < data.peakBases && mode.equals("narrow"))
            warnings.add("WARNING. Blacklist subtraction retains the original MACS metadata. "
                    + "Summit offsets on trimmed segments still refer to the raw peaks.");

        var totals = new LinkedHashMap<String, Long>();
        totals.put("input_records", c.records);
        totals.put("mapped_reads", c.mapped);
        totals.put("reads_in_peaks", c.hits);
        totals.put("n_peaks", (long) data.rows.size());
        totals.put("peak_bases", data.peakBases);
        totals.put("blacklist_rows", data.blacklistRows);
        totals.put("retained_segments", segments.count);
        totals.put("retained_bases", segments.bases);
        totals.put("effective_genome_size", HG38);
        totals.put("output_rows", 1L);
        return totals;
    }
}
