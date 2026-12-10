/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.SAMRecord;
import java.util.Map;
import java.util.Set;
import java.util.TreeMap;
import static org.jlinalg.cli.AtaqvReadCounts.Field.*;

/** Nested, mutually exclusive diagnoses from the published ataqv 1.0.0 read classifier. */
final class AtaqvReadCounts {
    enum Field {
        TOTAL_READS,
        HQAA,
        FORWARD_READS,
        REVERSE_READS,
        SECONDARY_READS,
        SUPPLEMENTARY_READS,
        DUPLICATE_READS,
        PAIRED_READS,
        PAIRED_AND_MAPPED_READS,
        PROPERLY_PAIRED_AND_MAPPED_READS,
        FR_READS,
        FF_READS,
        RF_READS,
        RR_READS,
        FIRST_READS,
        SECOND_READS,
        FORWARD_MATE_READS,
        REVERSE_MATE_READS,
        UNMAPPED_READS,
        UNMAPPED_MATE_READS,
        QCFAILED_READS,
        UNPAIRED_READS,
        READS_WITH_MATE_MAPPED_TO_DIFFERENT_REFERENCE,
        READS_MAPPED_WITH_ZERO_QUALITY,
        READS_MAPPED_AND_PAIRED_BUT_IMPROPERLY,
        UNCLASSIFIED_READS,
        MAXIMUM_PROPER_PAIR_FRAGMENT_SIZE,
        READS_WITH_MATE_TOO_DISTANT,
        TOTAL_AUTOSOMAL_READS,
        TOTAL_MITOCHONDRIAL_READS,
        DUPLICATE_AUTOSOMAL_READS,
        DUPLICATE_MITOCHONDRIAL_READS,
        HQAA_TF_COUNT,
        HQAA_MONONUCLEOSOMAL_COUNT,
        HQAA_IN_PEAKS,
        DUPLICATES_IN_PEAKS,
        DUPLICATES_NOT_IN_PEAKS,
        PPM_IN_PEAKS,
        PPM_NOT_IN_PEAKS
    }
    final long[] counts = new long[Field.values().length];
    final long[] mapq = new long[256];
    final long[] fragments = new long[1001];
    final long[] peakHits;
    private final Map<Long, Long> improperLengths = new TreeMap<>();
    private long mapqSum;

    AtaqvReadCounts(int peakCount) {
        peakHits = new long[peakCount];
    }

    long get(Field field) { return counts[field.ordinal()]; }
    private void add(Field field) { counts[field.ordinal()]++; }

    void accept(SAMRecord read, Set<String> autosomes, String mitochondrial, AtaqvPeaks peaks) {
        int flags = read.getFlags();
        int quality = read.getMappingQuality();
        long insert = read.getInferredInsertSize();
        long length = Math.abs(insert);
        boolean reverse = (flags & 0x10) != 0;
        boolean mateReverse = (flags & 0x20) != 0;
        boolean dup = (flags & 0x400) != 0;
        boolean primary = (flags & (0x100 | 0x800)) == 0;
        add(TOTAL_READS);
        mapq[quality]++;
        mapqSum += quality;
        add(reverse ? REVERSE_READS : FORWARD_READS);
        add(mateReverse ? REVERSE_MATE_READS : FORWARD_MATE_READS);
        if ((flags & 0x100) != 0) add(SECONDARY_READS);
        if ((flags & 0x800) != 0) add(SUPPLEMENTARY_READS);
        if (dup) add(DUPLICATE_READS);
        if ((flags & 0x40) != 0) add(FIRST_READS);
        if ((flags & 0x80) != 0) add(SECOND_READS);
        if ((flags & 1) != 0) add(PAIRED_READS);

        if ((flags & 0x200) != 0) { add(QCFAILED_READS); return; }
        if ((flags & 1) == 0) { add(UNPAIRED_READS); return; }
        if ((flags & 4) != 0) { add(UNMAPPED_READS); return; }
        if ((flags & 8) != 0) { add(UNMAPPED_MATE_READS); return; }

        boolean sameReference = read.getReferenceIndex().equals(read.getMateReferenceIndex());
        // Upstream tests each zero-based position against zero.
        boolean oriented = sameReference && read.getAlignmentStart() != 1 && read.getMateAlignmentStart() != 1;
        boolean rf = oriented && reverse != mateReverse && ((reverse && insert > 0) || (mateReverse && insert < 0));
        if (rf) { add(RF_READS); return; }
        if (!reverse && !mateReverse) { add(FF_READS); return; }
        if (reverse && mateReverse) { add(RR_READS); return; }
        if (quality == 0) { add(READS_MAPPED_WITH_ZERO_QUALITY); return; }

        add(PAIRED_AND_MAPPED_READS);
        if ((flags & 2) == 0) {
            if (!sameReference) add(READS_WITH_MATE_MAPPED_TO_DIFFERENT_REFERENCE);
            else improperLengths.merge(length, 1L, Long::sum);
            return;
        }
        add(PROPERLY_PAIRED_AND_MAPPED_READS);
        if (oriented && ((reverse && insert < 0) || (mateReverse && insert > 0))) add(FR_READS);
        if (primary) counts[MAXIMUM_PROPER_PAIR_FRAGMENT_SIZE.ordinal()] =
                Math.max(get(MAXIMUM_PROPER_PAIR_FRAGMENT_SIZE), length);
        if (read.getReferenceIndex() < 0) return;
        String reference = read.getReferenceName();
        if (reference.equals(mitochondrial)) {
            add(TOTAL_MITOCHONDRIAL_READS);
            if (dup) add(DUPLICATE_MITOCHONDRIAL_READS);
            return;
        }
        if (!autosomes.contains(reference)) return;
        add(TOTAL_AUTOSOMAL_READS);
        boolean hqaa = !dup && primary && quality >= 30;
        if (!peaks.ordered.isEmpty()) {
            long start = (long) read.getAlignmentStart() - 1;
            long end = Math.max(start + 1, read.getAlignmentEnd());
            int hits = peaks.count(reference, start, end, peakHits, hqaa);
            add(hits > 0 ? PPM_IN_PEAKS : PPM_NOT_IN_PEAKS);
            if (dup) add(hits > 0 ? DUPLICATES_IN_PEAKS : DUPLICATES_NOT_IN_PEAKS);
            if (hqaa) counts[HQAA_IN_PEAKS.ordinal()] += hits;
        }
        if (dup) add(DUPLICATE_AUTOSOMAL_READS);
        if (!hqaa) return;
        add(HQAA);
        if (length < fragments.length) fragments[(int) length]++;
        if (length >= 50 && length <= 100) add(HQAA_TF_COUNT);
        if (length >= 150 && length <= 200) add(HQAA_MONONUCLEOSOMAL_COUNT);
    }

    void finish() {
        long max = get(MAXIMUM_PROPER_PAIR_FRAGMENT_SIZE);
        improperLengths.forEach((length, count) -> {
            Field diagnosis = length > max ? READS_WITH_MATE_TOO_DISTANT : READS_MAPPED_AND_PAIRED_BUT_IMPROPERLY;
            counts[diagnosis.ordinal()] += count;
        });
        improperLengths.clear();
    }

    double meanMapq() { return (double) mapqSum / get(TOTAL_READS); }

    /** 1.0.0's rank bins include both endpoints, changing its median at bin boundaries. */
    double medianMapq() {
        long total = get(TOTAL_READS);
        if (total == 0) return 0;
        long left = (total - 1) / 2, right = total / 2, start = 0;
        double result = 0;
        for (int q = 0; q < mapq.length; q++) {
            if (mapq[q] == 0) continue;
            long end = start + mapq[q];
            if (start <= left && left <= end) result += q;
            if (start <= right && right <= end) result = (result + q) / 2;
            start = end;
        }
        return result;
    }
}
