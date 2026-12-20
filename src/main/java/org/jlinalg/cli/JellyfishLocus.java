/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedWriter;
import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.StandardOpenOption;

/**
 * Locityper 0.18.0 reference-locus subtraction and per-haplotype count projection.
 * See tprodanov/locityper a052a50, src/seq/counts.rs (fetch and off_target_counts)
 * and src/command/add.rs (reference N masking). The TSV also exposes raw counts.
 */
final class JellyfishLocus {
    record Stats(long rows, long maskedWindows, long absentWindows, long saturatedWindows,
                 long haplotypes, long inconsistentKeys) {}

    private final JellyfishDatabase db;
    private final int k, cap;
    private final long mask;
    private final LocusWords words = new LocusWords();
    private long rows, masked, absent, saturated, haplotypes, inconsistent;

    private JellyfishLocus(JellyfishDatabase db) throws IOException {
        this.db = db;
        k = db.k();
        if (k < 1 || k > 31 || (k & 1) == 0)
            throw new IOException("Locus projection requires an odd k from 1 to 31.");
        mask = (1L << (2 * k)) - 1;
        cap = db.counterBytes() == 1 ? 255 : 65535;
    }

    static Stats write(JellyfishDatabase db, Path referenceLocus, Path haplotypes, Path outputTsv)
            throws IOException {
        JellyfishLocus locus = new JellyfishLocus(db);
        // CREATE_NEW must succeed before an exception can trigger cleanup.
        BufferedWriter writer = Files.newBufferedWriter(outputTsv, StandardCharsets.UTF_8,
                StandardOpenOption.CREATE_NEW);
        try (writer) {
            writer.write("role\tid\tstart0\tcanonical_kmer\traw_count\teffective_count"
                    + "\tlocal_multiplicity\toff_target_count\tmasked\n");
            return locus.project(referenceLocus, haplotypes, writer);
        } catch (IOException | RuntimeException e) {
            try { Files.deleteIfExists(outputTsv); }
            catch (IOException cleanup) { e.addSuppressed(cleanup); }
            throw e;
        }
    }

    private Stats project(Path referenceLocus, Path queries, BufferedWriter out) throws IOException {
        Windows reference = new Windows(true, out);
        JellyfishWords.read(referenceLocus, reference);
        if (reference.id == null) throw new IOException("Supply exactly one reference locus FASTA record.");
        // Revisit the locus only after all local multiplicities are known.
        reference.replay();
        if (queries != null) JellyfishWords.read(queries, new Windows(false, out));
        return new Stats(rows, masked, absent, saturated, haplotypes, inconsistent);
    }

    private final class Windows implements JellyfishWords.Visitor {
        private final boolean reference;
        private final BufferedWriter out;
        private StringBuilder bases;
        private String id;
        private long forward, reverse, length, maskedUntil;
        private boolean hasAmbiguity;

        Windows(boolean reference, BufferedWriter out) {
            this.reference = reference;
            this.out = out;
            if (reference) bases = new StringBuilder();
        }

        @Override public void start(String name) throws IOException {
            if (reference && id != null) throw new IOException("Supply exactly one reference locus FASTA record.");
            id = name;
            forward = reverse = length = maskedUntil = 0;
            if (!reference) haplotypes++;
        }

        @Override public void base(char base) throws IOException {
            int code = JellyfishWords.code(base);
            if (code < 0) {
                if (!reference) throw new IOException("Ambiguous haplotype base in " + id
                        + " at position " + (length + 1) + ". Supply unambiguous haplotypes.");
                if ("NRYKMSWBDHV".indexOf(base) < 0)
                    throw new IOException("Invalid reference locus base at position " + (length + 1));
                // Upstream substitutes A for all standardized N runs before counting.
                code = 0;
                hasAmbiguity = true;
                maskedUntil = length + k;
            }
            forward = ((forward << 2) | code) & mask;
            reverse = (reverse >>> 2) | ((long)(3 - code) << (2 * (k - 1)));
            if (bases != null) bases.append(base);
            if (++length < k) return;
            long key = Math.min(forward, reverse);
            boolean ambiguous = length <= maskedUntil;
            if (bases != null) words.add(key, ambiguous);
            else emit(key, ambiguous);
        }

        void replay() throws IOException {
            StringBuilder sequence = bases;
            bases = null;
            forward = reverse = length = maskedUntil = 0;
            for (int i = 0; i < sequence.length(); i++) base(sequence.charAt(i));
        }

        private void emit(long key, boolean ambiguous) throws IOException {
            int slot = words.slot(key);
            int local = words.multiplicity[slot];
            long raw = dbCount(slot, key);
            // Missing and filtered singleton keys both query as zero. Locityper floors both to one.
            int effective = (int)Math.max(1L, Math.min(cap, raw));
            long off = effective;
            if (local < 0) {
                // First occurrence of this substituted key intersected a masked run.
                off = 0;
            } else if (effective != cap) {
                off = Math.max(0, effective - local);
            }
            if (ambiguous) masked++;
            else if (raw == 0) absent++;
            else if (effective == cap) saturated++;
            rows++;
            out.write((reference ? "reference" : "haplotype") + "\t" + id + "\t" + (length - k)
                    + "\t" + JellyfishWords.decode(key, k) + "\t" + raw + "\t" + (ambiguous ? 0 : effective)
                    + "\t" + Math.abs(local) + "\t" + off + "\t" + ambiguous + "\n");
        }

        private long dbCount(int slot, long key) throws IOException {
            if (words.multiplicity[slot] == 0) return db.count(key);
            if (words.raw[slot] < 0) {
                long count = db.count(key);
                words.raw[slot] = count;
                long effective = Math.max(1L, Math.min(cap, count));
                if (!hasAmbiguity && effective < cap && words.multiplicity[slot] > effective) inconsistent++;
            }
            return words.raw[slot];
        }
    }

    /** Compact, unboxed map of reference keys only. No growing cache across haplotypes. */
    private static final class LocusWords {
        private long[] keys = new long[64];
        private long[] raw = new long[64];
        // Zero marks an empty slot. A negative sign records a masked first occurrence.
        private int[] multiplicity = new int[64];
        private int size;

        int slot(long key) {
            int mask = keys.length - 1;
            int i = (int)((key * 0x9e3779b97f4a7c15L) >>> Long.numberOfLeadingZeros(mask));
            while (multiplicity[i] != 0 && keys[i] != key) i = (i + 1) & mask;
            return i;
        }

        void add(long key, boolean ambiguous) throws IOException {
            int i = slot(key);
            if (multiplicity[i] == 0) {
                if (size >= keys.length - keys.length / 4) {
                    grow();
                    i = slot(key);
                }
                size++;
                keys[i] = key;
                raw[i] = -1;
                multiplicity[i] = ambiguous ? -1 : 1;
            } else {
                multiplicity[i] += Integer.signum(multiplicity[i]);
            }
        }

        private void grow() throws IOException {
            if (keys.length >= (1 << 30)) throw new IOException("Reference locus is too large. Supply one region.");
            long[] oldKeys = keys;
            int[] oldCounts = multiplicity;
            keys = new long[oldKeys.length * 2];
            multiplicity = new int[keys.length];
            // All lookups are deferred until the reference multiplicity pass has finished.
            raw = new long[keys.length];
            for (int i = 0; i < oldKeys.length; i++) {
                if (oldCounts[i] == 0) continue;
                int j = slot(oldKeys[i]);
                keys[j] = oldKeys[i];
                multiplicity[j] = oldCounts[i];
                raw[j] = -1;
            }
        }
    }
}
