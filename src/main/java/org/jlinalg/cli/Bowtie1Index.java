/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedInputStream;
import java.io.ByteArrayOutputStream;
import java.io.Closeable;
import java.io.DataInputStream;
import java.io.EOFException;
import java.io.IOException;
import java.io.OutputStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.charset.StandardCharsets;
import java.util.ArrayList;
import java.util.List;

/** Bowtie 1 nucleotide index metadata and packed reference decoding, independent of the aligner. */
final class Bowtie1Index {
    final int width;
    final int offRate;
    final int ftabChars;
    final long bases;
    final long fragments;
    final boolean littleEndian;
    final long[] lengths;
    final List<byte[]> names;

    private Bowtie1Index(int width, int offRate, int ftabChars, long bases, long fragments,
                         boolean littleEndian, long[] lengths, List<byte[]> names) {
        this.width = width;
        this.offRate = offRate;
        this.ftabChars = ftabChars;
        this.bases = bases;
        this.fragments = fragments;
        this.littleEndian = littleEndian;
        this.lengths = lengths;
        this.names = names;
    }

    private static final class Words implements Closeable {
        final DataInputStream in;
        final int width;
        final boolean little;
        final long size;
        long pos;

        Words(Path file, int width) throws IOException {
            this.width = width;
            size = Files.size(file);
            in = new DataInputStream(new BufferedInputStream(Files.newInputStream(file), 65536));
            try {
                int marker = in.readInt();
                if (marker != 1 && marker != 0x01000000) throw new IOException("Invalid Bowtie 1 index endian marker in " + file);
                little = marker != 1;
                pos = 4;
            } catch (IOException e) {
                in.close();
                throw e;
            }
        }

        int integer() throws IOException {
            pos += 4;
            int x = in.readInt();
            return little ? Integer.reverseBytes(x) : x;
        }

        long offset() throws IOException {
            if (width == 4) return Integer.toUnsignedLong(integer());
            pos += 8;
            long raw = in.readLong();
            long value = little ? Long.reverseBytes(raw) : raw;
            if (value < 0) throw new IOException("Bowtie offset exceeds the supported signed 64-bit file range.");
            return value;
        }

        void skip(long n) throws IOException {
            if (n < 0 || n > size - pos) throw new EOFException("Truncated Bowtie primary index section; restore the matching .1 index file.");
            in.skipNBytes(n);
            pos += n;
        }

        int next() throws IOException { pos++; return in.readUnsignedByte(); }
        public void close() throws IOException { in.close(); }
    }

    static Bowtie1Index open(Path primary, int width) throws IOException {
        try (Words w = new Words(primary, width)) {
            long bases = w.offset();
            int lineRate = w.integer(), linesPerSide = w.integer();
            int offRate = w.integer(), ftab = w.integer();
            int flags = w.integer();  // Nonnegative legacy chunk rates predate index flags.
            if (flags < 0 && ((-(long) flags) & 2) != 0) {
                throw new IOException("Legacy colorspace index. Use bowtie-inspect from the release that built it; native inspection supports nucleotide indexes.");
            }
            if (bases == 0 || lineRate < 0 || lineRate > 30 || linesPerSide < 1 || offRate < 0
                    || offRate > 30 || ftab < 1 || ftab > 15) throw new IOException("Invalid Bowtie 1 index header parameters.");
            long side = Math.multiplyExact(1L << lineRate, linesPerSide);
            long pairPayload = Math.multiplyExact(2L, side - 2L * width);
            if (pairPayload <= 0) throw new IOException("Invalid Bowtie 1 BWT side capacity.");
            long pairs = 1 + (bases / 4) / pairPayload;
            long sequences = w.offset();
            if (sequences == 0 || sequences > (w.size - w.pos) / width || sequences > Integer.MAX_VALUE - 8) {
                throw new IOException("Invalid reference count in Bowtie primary index.");
            }
            long[] lengths = new long[(int)sequences];
            long fullLength = 0;
            for (int i = 0; i < lengths.length; i++) {
                lengths[i] = w.offset();
                fullLength = Math.addExact(fullLength, lengths[i]);
            }
            if (fullLength < bases) throw new IOException("Indexed bases exceed the reference lengths in .1.");
            long fragments = w.offset();
            if (fragments < sequences || fragments > bases) throw new IOException("Invalid number of indexed reference runs.");
            w.skip(Math.multiplyExact(fragments, 3L * width));
            w.skip(Math.multiplyExact(pairs, Math.multiplyExact(2L, side)));
            w.skip(6L * width); // Sentinel row plus the five cumulative base counts.
            w.skip(Math.multiplyExact((1L << (2 * ftab)) + 1 + 2L * ftab, width));
            var names = new ArrayList<byte[]>();
            var name = new ByteArrayOutputStream();
            while (true) {
                int value = w.next();
                if (value == 0 || value == '\n') {
                    if (name.size() > 0 || value == '\n') {
                        names.add(name.toByteArray());
                        name.reset();
                    }
                    if (names.size() > sequences) throw new IOException("Too many reference names in the .1 index.");
                    if (value == 0) break;
                } else name.write(value);
            }
            if (names.size() != sequences || w.pos != w.size) throw new IOException("Malformed or incomplete Bowtie reference names section.");
            return new Bowtie1Index(width, offRate, ftab, bases, fragments, w.little, lengths, names);
        } catch (ArithmeticException | EOFException e) {
            throw new IOException("Truncated or inconsistent Bowtie primary index. Restore the correct .1 file for this basename.", e);
        }
    }

    void writeNames(OutputStream output) throws IOException {
        for (byte[] name : names) {
            output.write(name);
            output.write('\n');
        }
    }

    void writeSummary(OutputStream output) throws IOException {
        ascii(output, "SA-Sample\t1 in " + (1L << offRate) + "\nFTab-Chars\t" + ftabChars + "\n");
        for (int i = 0; i < names.size(); i++) {
            ascii(output, "Sequence-" + (i+1) + "\t");
            output.write(names.get(i));
            ascii(output, "\t" + lengths[i] + "\n");
        }
    }

    private static void ascii(OutputStream output, String s) throws IOException {
        output.write(s.getBytes(StandardCharsets.US_ASCII));
    }

    /** Return how many indexed sequences consist only of single-base unambiguous runs. */
    long writeFasta(Path records, Path packed, int across, OutputStream output) throws IOException {
        long expectedPackedBytes = (bases - 1) / 4 + 1;
        if (Files.size(packed) != expectedPackedBytes) throw new IOException("Packed .4 reference size disagrees with .1; restore matching index members.");
        try (Words meta = new Words(records, width);
             var reference = new BufferedInputStream(Files.newInputStream(packed), 65536)) {
            // bowtie-build --big can use different byte orders for .1 and .3.
            long recordsCount = meta.offset();
            if (recordsCount == 0 || Math.multiplyExact(recordsCount, 2L * width + 1) != meta.size - meta.pos) {
                throw new IOException("Truncated or malformed .3 reference run table.");
            }
            var fasta = new Lines(output, across > 0 ? across : 60000);
            long canonical = 0, runs = 0, position = 0, singletonOnly = 0;
            int seq = -1, packedByte = 0;
            boolean active = false, hasLongRun = false;
            for (long r = 0; r < recordsCount; r++) {
                long gap = meta.offset(), length = meta.offset();
                int first = meta.next();
                if (first > 1) throw new IOException("Invalid reference-start flag in .3.");
                if (first == 1) {
                    if (active) {
                        fasta.finish(lengths[seq] - position);
                        if (!hasLongRun) singletonOnly++;
                    }
                    active = length > 0;
                    if (active) {
                        if (++seq >= names.size()) throw new IOException("Too many sequences in .3 for the .1 index.");
                        output.write('>');
                        output.write(names.get(seq));
                        output.write('\n');
                        position = 0;
                        hasLongRun = false;
                    }
                }
                // Zero-length records may describe omitted all-N inputs. The .1 lengths
                // identify the exact trailing N count for each retained sequence.
                if (length == 0) continue;
                if (!active || gap > lengths[seq] - position || length > lengths[seq] - position - gap
                        || length > bases - canonical) throw new IOException("Reference run exceeds the bounds declared in .1.");
                hasLongRun |= length > 1;
                position += gap + length;
                fasta.gaps(gap);
                for (long i = 0; i < length; i++, canonical++) {
                    if ((canonical & 3) == 0) {
                        packedByte = reference.read();
                        if (packedByte < 0) throw new EOFException("Truncated .4 packed reference sequence.");
                    }
                    fasta.base("ACGT".charAt((packedByte >>> ((canonical & 3) * 2)) & 3));
                }
                runs++;
            }
            if (active) {
                fasta.finish(lengths[seq] - position);
                if (!hasLongRun) singletonOnly++;
            }
            if (seq + 1 != names.size() || canonical != bases || runs != fragments) {
                throw new IOException("The .1/.3/.4 indexed sequences or run totals disagree; restore the files from one build.");
            }
            return singletonOnly;
        } catch (ArithmeticException | EOFException e) {
            throw new IOException("Truncated or inconsistent reference data; restore matching .3 and .4 files.", e);
        }
    }

    private static final class Lines {
        final OutputStream out;
        final int width;
        int column;

        Lines(OutputStream out, int width) { this.out = out; this.width = width; }

        void base(int c) throws IOException {
            out.write(c);
            if (++column == width) {
                out.write('\n');
                column = 0;
            }
        }

        void gaps(long n) throws IOException {
            for (long i = 0; i < n; i++) base('N');
        }

        void finish(long trailingNs) throws IOException {
            gaps(trailingNs);
            if (column > 0) out.write('\n');
            column = 0;
        }
    }
}
