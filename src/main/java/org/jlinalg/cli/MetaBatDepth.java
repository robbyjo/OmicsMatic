/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.CigarOperator;
import htsjdk.samtools.SAMRecord;
import htsjdk.samtools.SAMSequenceRecord;
import htsjdk.samtools.SamReader;
import htsjdk.samtools.SamReaderFactory;
import htsjdk.samtools.ValidationStringency;
import java.io.IOException;
import java.math.BigDecimal;
import java.math.MathContext;
import java.math.RoundingMode;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.Map;

/** Unweighted JGI depth-table calculations in the coordinate and precision conventions of MetaBAT 2.12.1. */
final class MetaBatDepth {
    record Options(float identity, int mapq, int maxEdge, int minLength, boolean variance) {}
    record Contig(String name, int length) {}
    private record ReadStats(int aligned, int indels, int substitutions, int overlapSubstitutions, boolean hasNm) {}
    private static final MathContext PRINT_PRECISION = new MathContext(6, RoundingMode.HALF_EVEN);

    private static final class Sample {
        final String name;
        final float[] mean;
        final float[] variance;
        final long[] overlaps;
        long reads, accepted, missingNm;
        int readLength;

        Sample(String name, int targets) {
            this.name = name;
            mean = new float[targets];
            variance = new float[targets];
            overlaps = new long[targets];
        }
    }

    private static ReadStats identity(SAMRecord rec, String firstReference) throws IOException {
        boolean useReference = rec.getReferenceIndex() == 0 && firstReference != null;
        int aligned = 0, indels = 0, substitutions = 0, query = 0, pos = rec.getAlignmentStart() - 1;
        boolean lastMatchIsM = false;
        byte[] bases = useReference ? rec.getReadBases() : null;
        for (var element : rec.getCigar()) {
            CigarOperator op = element.getOperator();
            int n = element.getLength();
            switch (op) {
                case M -> {
                    lastMatchIsM = true;
                    aligned = Math.addExact(aligned, n);
                    if (useReference) {
                        for (int i = 0; i < n; i++)
                            if (firstReference.charAt(pos + i) != bases[query + i]) substitutions++;
                    }
                }
                case X -> {
                    lastMatchIsM = false;
                    aligned = Math.addExact(aligned, n);
                    substitutions = Math.addExact(substitutions, n);
                }
                case EQ -> aligned = Math.addExact(aligned, n);
                case I, D -> indels = Math.addExact(indels, n);
                default -> { /* Clips and reference skips do not enter the identity denominator. */ }
            }
            if (op.consumesReadBases()) query = Math.addExact(query, n);
            if (op.consumesReferenceBases()) pos = Math.addExact(pos, n);
        }
        if (aligned == 0 || query != rec.getReadLength())
            throw new IOException("Invalid alignment length for read " + rec.getReadName());
        Integer nm = rec.getIntegerAttribute("NM");
        if (nm != null) {
            int fromNm = Math.subtractExact(nm, indels);
            if (fromNm < 0 || fromNm > aligned)
                throw new IOException("CIGAR, reference or NM mismatch for read " + rec.getReadName());
            // The distributed executable uses the last M/X operator to choose the identity estimate.
            // Its no-variance overlap always uses NM minus indels, even when those estimates differ.
            if (lastMatchIsM && !useReference) substitutions = fromNm;
            return new ReadStats(aligned, indels, substitutions, fromNm, true);
        }
        return new ReadStats(aligned, indels, substitutions, 0, false);
    }

    private static long contribute(SAMRecord rec, int[] changes, int length, int edge, ReadStats stats) {
        int left = (long)length > 2L * edge ? edge : 0;
        int right = length - left;
        int pos = rec.getAlignmentStart() - 1;
        long overlap = 0;
        for (var element : rec.getCigar()) {
            CigarOperator op = element.getOperator();
            if (!op.consumesReferenceBases()) continue;
            int end = Math.addExact(pos, element.getLength());
            if (op.consumesReadBases()) {
                if (changes != null) {
                    changes[pos] = Math.addExact(changes[pos], 1);
                    if (end < length) changes[end] = Math.subtractExact(changes[end], 1);
                }
                overlap += Math.max(0, Math.min(end, right) - Math.max(pos, left));
            }
            pos = end;
        }
        // The no-variance route subtracts NM substitutions after trimming each read's aligned blocks.
        return Math.max(0, overlap - stats.overlapSubstitutions());
    }

    private static void finish(Sample sample, int index, int[] changes, int edge) {
        if (index < 0 || changes == null) return;
        int length = changes.length;
        int left = (long)length > 2L * edge + 1 ? edge : 0;
        int end = length - left;
        int count = end - left;
        int depth = 0;
        float sum = 0;
        for (int i = 0; i < end; i++) {
            depth = Math.addExact(depth, changes[i]);
            changes[i] = depth;
            if (i >= left) sum = (float)((double)sum + depth);
        }
        float mean = sum / count;
        float squares = 0;
        for (int i = left; i < end; i++) {
            float difference = changes[i] - mean;
            squares += difference * difference;
        }
        sample.mean[index] = mean;
        sample.variance[index] = (float)(squares / (double)(count - 1));
    }

    private static Sample scan(SamReader reader, String name, List<Contig> contigs, String firstReference,
                               Options options) throws IOException {
        Sample sample = new Sample(name, contigs.size());
        int current = -1, lastPos = -1;
        int[] changes = null;
        long readBases = 0;
        try (var records = reader.iterator()) {
            while (records.hasNext()) {
                SAMRecord rec = records.next();
                int target = rec.getReferenceIndex(), pos = rec.getAlignmentStart() - 1;
                sample.reads++;
                readBases = Math.addExact(readBases, rec.getReadLength());
                if (target >= 0 && (target < current || (target == current && pos < lastPos)))
                    throw new IOException("BAM is not coordinate sorted at " + rec.getReadName());
                if ((rec.getFlags() & (0x100 | 0x200 | 0x400 | 0x4)) != 0 || rec.getMappingQuality() < options.mapq()) continue;
                if (target < 0 || target >= contigs.size() || pos < 0 || rec.getAlignmentEnd() > contigs.get(target).length())
                    throw new IOException("Alignment outside its contig for read " + rec.getReadName());
                sample.readLength = Math.toIntExact(readBases / sample.reads);
                int edge = Math.min(options.maxEdge(), sample.readLength);
                if (target != current) {
                    // JGI closes the previous target using the running read length including this read.
                    finish(sample, current, changes, edge);
                    current = target;
                    changes = options.variance() ? new int[contigs.get(target).length()] : null;
                }
                lastPos = pos;
                ReadStats stats = identity(rec, firstReference);
                if (!stats.hasNm()) sample.missingNm++;
                double identity = (stats.aligned() - stats.substitutions()) /
                        ((double)stats.aligned() + stats.indels());
                if (identity < options.identity()) continue;
                long overlap = contribute(rec, changes, contigs.get(target).length(), edge, stats);
                sample.overlaps[target] = Math.addExact(sample.overlaps[target], overlap);
                sample.accepted++;
            }
        }
        finish(sample, current, changes, Math.min(options.maxEdge(), sample.readLength));
        // JGI finalizes every trailing target after the last alignment; internal empty targets retain zero.
        if (options.variance() && current >= 0) for (int i = current + 1; i < contigs.size(); i++)
            if (contigs.get(i).length() == 1) sample.variance[i] = Float.NaN;
        return sample;
    }

    private static String printed(float value) {
        if (!Float.isFinite(value)) return Float.isNaN(value) ? "-nan" : (value < 0 ? "-inf" : "inf");
        BigDecimal rounded = new BigDecimal((double)value).round(PRINT_PRECISION).stripTrailingZeros();
        int exponent = rounded.precision() - rounded.scale() - 1;
        if (exponent >= 6 || exponent < -4) {
            String mag = Integer.toString(Math.abs(exponent));
            return rounded.movePointLeft(exponent).toPlainString() + (exponent < 0 ? "e-" : "e+") +
                    (mag.length() == 1 ? "0" : "") + mag;
        }
        return rounded.toPlainString();
    }

    private static void table(Path destination, List<Contig> contigs, List<Sample> samples, Options options)
            throws IOException {
        try (var writer = Files.newBufferedWriter(destination)) {
            writer.write("contigName\tcontigLen\ttotalAvgDepth");
            for (Sample sample : samples) {
                writer.write("\t" + sample.name);
                if (options.variance()) writer.write("\t" + sample.name + "-var");
            }
            writer.write('\n');
            for (int i = 0; i < contigs.size(); i++) {
                Contig c = contigs.get(i);
                if (c.length() < options.minLength()) continue;
                float totalLength = 0;
                long totalDepth = 0;
                for (Sample sample : samples) {
                    int edge = Math.min(options.maxEdge(), sample.readLength);
                    float length = c.length();
                    float corrected = 2L * edge >= length ? length : length - 2L * edge;
                    if (!options.variance()) sample.mean[i] = sample.overlaps[i] / corrected;
                    // The 2.12.1 compound assignment converts the cumulative sum back to uint64 after each BAM.
                    totalDepth = (long)((float)totalDepth + sample.mean[i] * corrected);
                    totalLength += corrected;
                }
                float total = ((float)totalDepth / totalLength) * samples.size();
                writer.write(c.name() + "\t" + printed(c.length()) + "\t" + printed(total));
                for (Sample sample : samples) {
                    writer.write("\t" + printed(sample.mean[i]));
                    if (options.variance()) writer.write("\t" + printed(sample.variance[i]));
                }
                writer.write('\n');
            }
        }
    }

    static Map<String,Object> calculate(List<Path> bams, Path assembly, Options options, Path output) throws IOException {
        List<Contig> contigs = List.of();
        List<Sample> samples = new ArrayList<>();
        String firstReference = null;
        for (Path bam : bams) {
            try (SamReader reader = SamReaderFactory.makeDefault().validationStringency(ValidationStringency.SILENT)
                    .enable(SamReaderFactory.Option.VALIDATE_CRC_CHECKSUMS).open(bam)) {
                if (reader.type() != SamReader.Type.BAM_TYPE) throw new IOException("Expected binary BAM: " + bam);
                var dictionary = reader.getFileHeader().getSequenceDictionary();
                List<Contig> current = dictionary.getSequences().stream()
                        .map((SAMSequenceRecord seq) -> new Contig(seq.getSequenceName(), seq.getSequenceLength())).toList();
                if (current.isEmpty() || current.stream().anyMatch(c -> c.length() <= 0))
                    throw new IOException("A nonempty contig dictionary with positive lengths is required");
                if (samples.isEmpty()) {
                    contigs = current;
                    if (assembly != null) firstReference = firstReference(assembly, contigs);
                } else if (!contigs.equals(current)) throw new IOException("BAM contig dictionaries differ: " + bam);
                samples.add(scan(reader, bam.getFileName().toString(), contigs, firstReference, options));
            }
        }
        table(output, contigs, samples, options);
        long undefined = 0;
        if (options.variance()) for (Sample sample : samples) {
            for (int i = 0; i < contigs.size(); i++) {
                if (contigs.get(i).length() >= options.minLength() && Float.isNaN(sample.variance[i])) undefined++;
            }
        }
        return Map.of("contigs", contigs.size(), "bams", samples.size(), "undefined_variances", undefined,
                "reads", samples.stream().mapToLong(s -> s.reads).sum(),
                "accepted_reads", samples.stream().mapToLong(s -> s.accepted).sum(),
                "reads_missing_nm", samples.stream().mapToLong(s -> s.missingNm).sum());
    }

    private static String firstReference(Path path, List<Contig> contigs) throws IOException {
        // The original uses reference bases for mismatches only when target ID is zero.
        StringBuilder first = new StringBuilder();
        int index = -1, length = 0;
        try (var reader = FollowupSupport.textReader(path)) {
            for (String line; (line = reader.readLine()) != null;) {
                if (line.startsWith(">")) {
                    if (index >= 0 && length != contigs.get(index).length()) throw new IOException("Reference length mismatch");
                    if (++index >= contigs.size() || !line.substring(1).split("\\s+", 2)[0].equals(contigs.get(index).name()))
                        throw new IOException("Reference order or identifier differs from BAM dictionary");
                    length = 0;
                } else if (!line.isBlank()) {
                    if (index < 0) throw new IOException("Expected a FASTA header in " + path);
                    String bases = line.strip();
                    length = Math.addExact(length, bases.length());
                    if (index == 0) first.append(bases);
                }
            }
        }
        if (index != contigs.size() - 1 || length != contigs.get(index).length())
            throw new IOException("Reference size differs from BAM dictionary");
        return first.toString();
    }

    private MetaBatDepth() {}
}
