/* SPDX-License-Identifier: GPL-3.0-or-later
 * Adapted from lh3/yak r66, trioeval.c, Copyright (c) 2019- Dana-Farber Cancer Institute (MIT).
 */
package org.jlinalg.cli;

import java.io.BufferedWriter;
import java.io.IOException;
import java.io.UncheckedIOException;
import java.math.BigDecimal;
import java.math.RoundingMode;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.StandardOpenOption;
import java.util.function.LongToIntFunction;

/** Source-compatible trio phasing metrics from runs of parent-specific k-mer endpoints. */
final class YakTrioEval {
    private YakTrioEval() {}

    // The second #patKmer is also present in r66. The second numerical field counts maternal votes.
    private static final String HEADER = "C\tS  seqName     #patKmer  #patKmer  #pat-pat  #pat-mat  #mat-pat  #mat-mat  seqLen\n"
            + "C\tF  seqName     type      startPos  endPos    count\n"
            + "C\tW  #switchErr  denominator  switchErrRate\n"
            + "C\tH  #hammingErr denominator  hammingErrRate\n"
            + "C\tN  #totPatKmer #totMatKmer  errRate\nC\n";
    private static final long CHUNK_BASES = 1_000_000_000L;

    record Totals(long contigs, long informativeContigs, long switchErrors, long switchDenominator,
                  long hammingErrors, long hammingDenominator, long paternal, long maternal) {}

    static Totals evaluate(Path assembly, int k, int minStreak, boolean printErrors, boolean printFragments,
                           LongToIntFunction parentalFlags, Path outputFile) throws IOException {
        return evaluate(assembly, k, minStreak, printErrors, printFragments, parentalFlags, outputFile, CHUNK_BASES);
    }

    static Totals evaluate(Path assembly, int k, int minStreak, boolean printErrors, boolean printFragments,
                           LongToIntFunction parentalFlags, Path outputFile, long chunkBases) throws IOException {
        if (k < 1 || k > 63 || minStreak < 1 || chunkBases < 1)
            throw new IllegalArgumentException("Use k between 1 and 63 and positive streak and batch lengths.");
        try (var out = Files.newBufferedWriter(outputFile, StandardOpenOption.CREATE_NEW)) {
            out.write(HEADER);
            // Upstream emits all E/F records before S records within each complete sequence batch.
            // Spooling only the short S records keeps the same order even for millions of short reads.
            Path spool = Files.createTempFile(outputFile.toAbsolutePath().getParent(), ".yak-sequence-summaries-", ".tmp");
            try (var batch = new Batch(out, spool, chunkBases)) {
                YakSequences.read(assembly, (name, sequence) -> {
                    var contig = new Contig(name, k, minStreak, printErrors, printFragments, out);
                    try {
                        YakKmers.scan(sequence, k, (end, hash) -> {
                            int flag = parentalFlags.applyAsInt(hash);
                            contig.endpoint(end, flag < 0 ? 0 : flag & 15);
                        });
                    } catch (UncheckedIOException e) {
                        throw e.getCause();
                    }
                    contig.finish();
                    batch.add(contig, sequence.length());
                });
                return batch.finish();
            } finally {
                Files.deleteIfExists(spool);
            }
        }
    }

    /** Retain only the active informative streak and the last accepted fragment. */
    private static final class Contig {
        final String name;
        final int k, minStreak;
        final boolean errors, fragments;
        final BufferedWriter out;
        final long[] votes = new long[2], transitions = new long[4];
        int start, lastEnd = -1, streak, lastParent, fragmentStart;
        long fragmentEnd, fragmentStreaks;

        Contig(String name, int k, int minStreak, boolean errors, boolean fragments, BufferedWriter out) {
            this.name = name;
            this.k = k;
            this.minStreak = minStreak;
            this.errors = errors;
            this.fragments = fragments;
            this.out = out;
        }

        void endpoint(int end, int flag) {
            // Encoded 2: paternal high and maternal absent. Encoded 8: the reverse.
            int parent = flag == 2 ? 1 : flag == 8 ? 2 : 0;
            if (streak != 0 && (parent != streak || end != lastEnd + 1)) {
                try {
                    closeStreak();
                } catch (IOException ex) {
                    throw new UncheckedIOException(ex);
                }
            }
            if (parent != 0) {
                if (streak == 0) start = end;
                streak = parent;
            }
            lastEnd = end;
        }

        private void closeStreak() throws IOException {
            int parent = streak;
            streak = 0;
            long end = (long) lastEnd + 1;
            long length = end - start;
            if (length < minStreak) return;
            int index = parent - 1;
            long n = (length + k - 1) / k;
            votes[index] += n;
            transitions[3 * index] += n - 1;
            if (lastParent != 0) {
                transitions[2 * (lastParent - 1) + index]++;
                if (errors && lastParent != parent)
                    out.write("E\t" + name + "\t" + end + "\t" + lastParent + "\t" + parent + "\n");
            }
            if (lastParent != parent) {
                emitFragment();
                fragmentStart = start + 1 - k;
                fragmentStreaks = 0;
            }
            fragmentStreaks++;
            fragmentEnd = end + 1;
            lastParent = parent;
        }

        private void emitFragment() throws IOException {
            if (fragments && lastParent != 0)
                out.write("F\t" + name + "\t" + lastParent + "\t" + fragmentStart + "\t" + fragmentEnd + "\t" + fragmentStreaks + "\n");
        }

        void finish() throws IOException {
            if (streak != 0) closeStreak();
            emitFragment();
        }
    }

    private static final class Batch implements AutoCloseable {
        final BufferedWriter out;
        final Path spool;
        final long limit;
        BufferedWriter summaries;
        long bases, sequenceCount, informativeCount, switches, pairs, hamming, sites, paternal, maternal;

        Batch(BufferedWriter out, Path spool, long limit) throws IOException {
            this.out = out;
            this.spool = spool;
            this.limit = limit;
            summaries = Files.newBufferedWriter(spool);
        }

        void add(Contig c, int length) throws IOException {
            sequenceCount++;
            long p = c.votes[0], m = c.votes[1];
            paternal += p;
            maternal += m;
            if (p + m >= 2) {
                informativeCount++;
                switches += c.transitions[1] + c.transitions[2];
                for (long count : c.transitions) pairs += count;
                sites += p + m;
                hamming += Math.min(p, m);
            }
            summaries.write("S\t" + c.name + "\t" + p + "\t" + m + "\t" + c.transitions[0] + "\t" + c.transitions[1]
                    + "\t" + c.transitions[2] + "\t" + c.transitions[3] + "\t" + length + "\n");
            bases += length;
            if (bases >= limit) {
                drain();
                summaries = Files.newBufferedWriter(spool);
                bases = 0;
            }
        }

        void drain() throws IOException {
            summaries.close();
            try (var reader = Files.newBufferedReader(spool)) {
                reader.transferTo(out);
            }
        }

        Totals finish() throws IOException {
            drain();
            out.write("W\t" + switches + "\t" + pairs + "\t" + rate(switches, pairs) + "\n");
            out.write("H\t" + hamming + "\t" + sites + "\t" + rate(hamming, sites) + "\n");
            out.write("N\t" + paternal + "\t" + maternal + "\t" + rate(Math.min(paternal, maternal), paternal + maternal) + "\n");
            return new Totals(sequenceCount, informativeCount, switches, pairs, hamming, sites, paternal, maternal);
        }

        @Override public void close() throws IOException { summaries.close(); }
    }

    /** Linux r66 printf("%.6f") using the rounded IEEE double and its zero-denominator spelling. */
    static String rate(long numerator, long denominator) {
        if (denominator == 0) return "-nan";
        return new BigDecimal((double) numerator / denominator).setScale(6, RoundingMode.HALF_EVEN).toPlainString();
    }
}
