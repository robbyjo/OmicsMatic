/* Copyright (C) 2026 JLinAlg contributors
 * SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.github.luben.zstd.Zstd;
import com.github.luben.zstd.ZstdException;
import java.io.*;
import java.nio.ByteBuffer;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.util.*;
import java.util.zip.DataFormatException;
import java.util.zip.Inflater;
import org.jlinalg.genetics.RegenieInputs.Genotypes;
import org.jlinalg.genetics.RegenieTables.Sample;

/**
 * BGEN layout 2 step-2 input. Keep one probability block, the sample selection and a set
 * of rsIDs. The generic dosage reader cannot recover the posterior second moment for INFO.
 * Only unphased, biallelic, diploid probabilities have the REGENIE interpretation used here.
 */
final class RegenieBgen implements Closeable {
    record Person(Sample id, byte sex, boolean hasSex) {}
    record Marker(String chrom, int position, String id, String rsid, String first, String second, int bits) {
        String selectedId(boolean bySnpId) {
            if (!bySnpId) return rsid;
            if (!id.isBlank()) return id;
            if (!rsid.isBlank()) return rsid;
            return chrom + ":" + position + ":" + first + ":" + second;
        }
    }
    private record Header(List<Person> people, int compression) {}

    private final DataInputStream in;
    private final int n, compression;
    private final long variants;
    private final int[] selected;
    private final Set<String> seen = new HashSet<>();
    private final Inflater inflater;
    private byte[] raw = new byte[0], packed = new byte[0];
    private long count;
    private boolean closed;

    private static DataInputStream open(Genotypes bed) throws IOException {
        if (!bed.format().equals("bgen")) throw new IOException("Expected BGEN input");
        return new DataInputStream(new BufferedInputStream(Files.newInputStream(bed.input())));
    }

    static List<Person> samples(Genotypes bed) throws IOException {
        try (var input = open(bed)) {
            return header(input, bed).people();
        }
    }

    RegenieBgen(Genotypes bed) throws IOException {
        in = open(bed);
        try {
            compression = header(in, bed).compression();
            n = bed.sampleKeys().size();
            variants = bed.variants();
            selected = new int[n];
            inflater = compression == 1 ? new Inflater() : null;
        } catch (IOException | RuntimeException e) {
            in.close();
            throw e;
        }
    }

    @Override public void close() throws IOException {
        if (!closed) {
            closed = true;
            if (inflater != null) inflater.end();
            in.close();
        }
    }

    // RegenieInputs.inspect supplies the checked header counts and unique upstream keys.
    // With --sample it reads Oxford instead of the embedded identities. Check both here.
    private static Header header(DataInputStream in, Genotypes bed) throws IOException {
        long offset = u32(in), length = u32(in);
        int n = bed.sampleKeys().size();
        if (length < 20 || offset < length || offset + 4 >= Files.size(bed.input())
                || u32(in) != bed.variants() || u32(in) != n)
            throw new IOException("Invalid or changed BGEN header, sample count or variant count");
        int magic = in.readInt();
        if (magic != 0x6267656e && magic != 0) throw new IOException("Invalid BGEN magic");
        in.skipNBytes(length - 20);
        long flags = u32(in);
        if ((flags & 0x7ffffffcL) != 8 || (flags & 3) == 3)
            throw new IOException("Require BGEN layout 2 with uncompressed, zlib or zstd blocks");
        boolean embedded = (flags & 0x80000000L) != 0;
        if (!embedded && bed.sample() == null)
            throw new IOException("BGEN without sample identifiers needs an Oxford sample file");
        List<Person> people = identities(bed);
        if (embedded) {
            long block = u32(in);
            if (block < 8L + 3L * n || length + block > offset || u32(in) != n)
                throw new IOException("BGEN sample block has invalid length or sample count");
            long left = block - 8;
            boolean pairs = true, iids = bed.sample() != null;
            for (int i = 0; i < n; i++) {
                int size = u16(in);
                left -= 2L + size;
                if (size == 0 || left < 0) throw new IOException("Invalid embedded BGEN sample length");
                String id = string(in, size);
                pairs &= id.equals(bed.sampleKeys().get(i));
                iids &= id.equals(people.get(i).id().iid());
                if (!pairs && !iids)
                    throw new IOException("BGEN and sample IDs disagree at row " + (i + 1)
                            + ". Check sample order and use consistent FID_IID or unique IID values");
            }
            if (!pairs) {
                var ids = new HashSet<String>();
                for (var person : people)
                    if (!ids.add(person.id().iid()))
                        throw new IOException("Duplicate embedded IID. Supply unambiguous FID_IID identifiers");
            }
            if (left != 0) throw new IOException("BGEN sample block length differs from encoded identifiers");
            length += block;
        }
        in.skipNBytes(offset - length);
        return new Header(people, (int) (flags & 3));
    }

    private static List<Person> identities(Genotypes bed) throws IOException {
        var people = new ArrayList<Person>(bed.sampleKeys().size());
        if (bed.sample() == null) {
            for (String key : bed.sampleKeys()) {
                int split = key.indexOf('_');
                if (split < 1 || split != key.lastIndexOf('_') || split == key.length() - 1)
                    throw new IOException("Ambiguous embedded BGEN ID. Supply an Oxford sample file"
                            + " or encode each sample as a unique FID_IID with one underscore");
                people.add(new Person(new Sample(key.substring(0, split), key.substring(split + 1)),
                        (byte) 0, false));
            }
        } else {
            // REGENIE reads field four by position. Never mistake a phenotype for sex.
            try (var file = Files.newBufferedReader(bed.sample())) {
                String[] header = fields(file.readLine()), types = fields(file.readLine());
                if (header.length < 2 || !header[0].equals("ID_1") || !header[1].equals("ID_2")
                        || types.length != header.length || !types[0].equals("0") || !types[1].equals("0"))
                    throw new IOException("Oxford sample header and types must begin ID_1 ID_2 and 0 0");
                boolean hasSex = header.length >= 4;
                for (int j = 2; j < header.length; j++)
                    if (header[j].equalsIgnoreCase("sex") != (j == 3))
                        throw new IOException("Use ID_1 ID_2 missing sex in the Oxford sample file."
                                + " REGENIE reads sex from column four");
                for (int i = 0; i < bed.sampleKeys().size(); i++) {
                    String[] row = fields(file.readLine());
                    if (row.length != header.length) throw new IOException("Check Oxford sample row " + (i + 3));
                    Sample id = new Sample(row[0], row[1]);
                    if (!id.upstreamKey().equals(bed.sampleKeys().get(i)))
                        throw new IOException("Oxford sample identity changed at row " + (i + 3));
                    byte sex = switch (hasSex ? row[3] : "0") {
                        case "0", "NA" -> 0;
                        case "1" -> 1;
                        case "2" -> 2;
                        default -> throw new IOException("Use Oxford sex 1, 2, 0 or NA at row " + (i + 3));
                    };
                    people.add(new Person(id, sex, hasSex));
                }
                if (file.readLine() != null) throw new IOException("Too many Oxford sample rows");
            }
        }
        return List.copyOf(people);
    }

    private static String[] fields(String line) {
        return line == null ? new String[0] : line.strip().split("\\s+");
    }

    /** Fill selected dosages and posterior variances in request order. Both are NaN if missing. */
    Marker next(int[] indices, boolean first, double[] g, double[] variance) throws IOException {
        return next(indices, first, g, variance, null);
    }

    Marker next(int[] indices, boolean first, double[] g, double[] variance,
                RegenieNonAdditive model) throws IOException {
        return next(indices, first, g, variance, model, false);
    }

    Marker next(int[] indices, boolean first, double[] g, double[] variance,
                RegenieNonAdditive model, boolean bySnpId) throws IOException {
        if (closed) throw new IOException("BGEN reader closed");
        if (count == variants) return null;
        if (indices.length != g.length || g.length != variance.length || variance == g)
            throw new IOException("Supply separate BGEN dosage and variance vectors matching selected samples");
        Arrays.fill(selected, -1);
        for (int i = 0; i < indices.length; i++) {
            int j = indices[i];
            if (j < 0 || j >= n || selected[j] != -1) throw new IOException("Invalid BGEN sample selection");
            selected[j] = i;
        }
        try {
            String id = string(in, u16(in)), rsid = string(in, u16(in)), chrom = string(in, u16(in));
            if (!bySnpId && (rsid.isEmpty() || rsid.equals(".") || !seen.add(rsid)))
                throw new IOException("Missing or duplicate BGEN rsID at variant " + (count + 1));
            long position = u32(in);
            if (chrom.isEmpty() || position <= 0 || position > Integer.MAX_VALUE)
                throw new IOException("Check BGEN chromosome and position at " + rsid);
            if (u16(in) != 2) throw new IOException("Require biallelic BGEN markers at " + rsid);
            String a = string(in, u32(in)), b = string(in, u32(in));
            if (a.isEmpty() || b.isEmpty() || a.equals(b) || RegenieQt.unknown(a) || RegenieQt.unknown(b))
                throw new IOException("Require two distinct nonmissing BGEN alleles at " + rsid);
            int size = readBlock();
            int bits = decode(size, first, g, variance, model);
            if (++count == variants && in.read() != -1)
                throw new IOException("Trailing bytes after declared BGEN variants");
            var marker = new Marker(chrom, (int) position, id, rsid, a, b, bits);
            if (bySnpId && !seen.add(marker.selectedId(true)))
                throw new IOException("Duplicate panel SNP identifier at variant " + count);
            return marker;
        } catch (EOFException e) {
            throw new IOException("Truncated BGEN data at variant " + (count + 1), e);
        }
    }

    private int readBlock() throws IOException {
        long stored = u32(in);
        long decoded = compression == 0 ? stored : u32(in);
        // Ploidy bytes plus exactly two probabilities per sample, at most 32 bits each.
        if (decoded < 10L + n + (n + 3L) / 4 || decoded > 10L + 9L * n || decoded > Integer.MAX_VALUE - 9)
            throw new IOException("Invalid BGEN probability block length at variant " + (count + 1));
        int size = (int) decoded;
        if (raw.length <= size) raw = new byte[size + 1];
        if (compression == 0) {
            in.readFully(raw, 0, size);
        } else {
            // Bound input allocation before trusting the file's compressed-size field.
            if (stored <= 4 || stored > 2 * decoded + 65536 || stored > Integer.MAX_VALUE - 8)
                throw new IOException("Invalid BGEN compressed length at variant " + (count + 1));
            int bytes = (int) stored - 4;
            if (packed.length < bytes) packed = new byte[bytes];
            in.readFully(packed, 0, bytes);
            try {
                if (compression == 1) {
                    inflater.reset();
                    inflater.setInput(packed, 0, bytes);
                    if (inflater.inflate(raw, 0, size + 1) != size || !inflater.finished() || inflater.getRemaining() != 0)
                        throw new IOException("BGEN zlib length mismatch at variant " + (count + 1));
                } else if (Zstd.findFrameCompressedSize(packed, 0, bytes) != bytes
                        || Zstd.decompressByteArray(raw, 0, size, packed, 0, bytes) != size) {
                    throw new IOException("BGEN zstd length mismatch at variant " + (count + 1));
                }
            } catch (DataFormatException | ZstdException e) {
                throw new IOException("Cannot decompress BGEN variant " + (count + 1), e);
            }
        }
        return size;
    }

    private int decode(int size, boolean first, double[] g, double[] variance,
                       RegenieNonAdditive model) throws IOException {
        var header = ByteBuffer.wrap(raw).order(java.nio.ByteOrder.LITTLE_ENDIAN);
        if (header.getInt() != n || header.getShort() != 2)
            throw new IOException("BGEN probability dimensions differ at variant " + (count + 1));
        if (raw[6] != 2 || raw[7] != 2) throw new IOException("Require diploid BGEN min and max ploidy 2");
        if (raw[n + 8] != 0) throw new IOException("Require unphased BGEN probabilities");
        int bits = raw[n + 9] & 255;
        if (bits < 1 || bits > 32 || size != 10L + n + (2L * n * bits + 7) / 8)
            throw new IOException("BGEN precision and probability length disagree at variant " + (count + 1));
        long mask = (1L << bits) - 1, buffer = 0;
        int available = 0, offset = n + 10;
        for (int i = 0; i < n; i++) {
            int flag = raw[8 + i] & 255;
            if ((flag & 127) != 2)
                throw new IOException("Require diploid BGEN ploidy code at sample " + (i + 1));
            // Least-significant bit first. Validate even the samples excluded from this trait.
            long a, b;
            if (bits == 8) {
                a = raw[offset++] & 255;
                b = raw[offset++] & 255;
            } else {
                while (available < bits) {
                    buffer |= (raw[offset++] & 255L) << available;
                    available += 8;
                }
                a = buffer & mask;
                buffer >>>= bits;
                available -= bits;
                while (available < bits) {
                    buffer |= (raw[offset++] & 255L) << available;
                    available += 8;
                }
                b = buffer & mask;
                buffer >>>= bits;
                available -= bits;
            }
            boolean missing = (flag & 128) != 0;
            if (a + b > mask || missing && (a != 0 || b != 0))
                throw new IOException("Invalid BGEN probabilities at variant " + (count + 1) + ", sample " + (i + 1));
            int j = selected[i];
            if (j < 0) continue;
            if (missing) {
                g[j] = variance[j] = Double.NaN;
                continue;
            }
            double p0 = a / (double) mask, p1 = b / (double) mask;
            double homozygote = first ? Math.max(1 - p0 - p1, 0) : p0;
            if (model != null) model.probabilities(j, first ? mask - a - b : a, b);
            g[j] = p1 + 2 * homozygote;
            variance[j] = 4 * homozygote + p1 - g[j] * g[j];
        }
        if (buffer != 0) throw new IOException("Nonzero BGEN padding bits at variant " + (count + 1));
        return bits;
    }

    private static int u16(DataInput in) throws IOException {
        return Short.toUnsignedInt(Short.reverseBytes(in.readShort()));
    }

    private static long u32(DataInput in) throws IOException {
        return Integer.toUnsignedLong(Integer.reverseBytes(in.readInt()));
    }

    private static String string(DataInput in, long length) throws IOException {
        if (length > 1_048_576) throw new IOException("BGEN allele exceeds the 1 MiB reader limit");
        byte[] value = new byte[(int) length];
        in.readFully(value);
        String text = StandardCharsets.UTF_8.newDecoder().decode(ByteBuffer.wrap(value)).toString();
        if (text.chars().anyMatch(c -> Character.isWhitespace(c) || Character.isISOControl(c)))
            throw new IOException("BGEN identifiers and alleles must be single tokens");
        return text;
    }
}
