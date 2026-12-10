/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.genetics;

import java.io.IOException;
import java.io.Writer;
import java.math.BigDecimal;
import java.math.MathContext;
import java.math.RoundingMode;
import java.nio.ByteBuffer;
import java.nio.channels.FileChannel;
import java.nio.file.Path;
import java.nio.file.StandardOpenOption;
import java.util.HashMap;
import java.util.Map;

/** Streams UCSC WIG text from the full-resolution blocks of a local BigWig v4 file. */
public final class BigWigToWig implements AutoCloseable {
    private static final MathContext SIX_DIGITS = new MathContext(6, RoundingMode.HALF_EVEN);
    private final FileChannel channel;
    private final BigWigSignal.Reader reader;
    private final BigWigIndex indexReader;
    private final Map<String, Long> chromosomes;
    private final Map<String, Integer> ids = new HashMap<>();
    private final BigWigIndex.Index index;
    private final int[] cachedBits = new int[4096];
    private final String[] cachedText = new String[4096];

    public BigWigToWig(Path source) throws IOException {
        channel = FileChannel.open(source, StandardOpenOption.READ);
        try {
            reader = new BigWigSignal.Reader(channel, Long.MAX_VALUE, 10_000_000, 64 << 20);
            chromosomes = reader.readDictionary(true);
            reader.chromosomes.forEach((id, chr) -> ids.put(chr.name(), id));
            indexReader = new BigWigIndex(reader);
            index = reader.indexOffset == 0 ? null : indexReader.load(reader.dataOffset, reader.indexOffset);
        } catch (IOException | RuntimeException failure) {
            channel.close();
            throw failure;
        }
    }

    /** UCSC traverses chromosome keys in B+tree file order for whole-file export. */
    public Map<String, Long> chromosomes() { return chromosomes; }

    /** Writes intersecting raw items, preserving full bounds. A BED4 name selects UCSC's named output. */
    public long write(String chromosome, long start, long end, String name, Writer output) throws IOException {
        Integer id = ids.get(chromosome);
        if (start < 0 || end > 0xffff_ffffL || end < start) throw new IOException("Invalid unsigned BigWig query bounds");
        if (index == null || id == null) return 0;
        long lower = BigWigIndex.key(id, start), upper = BigWigIndex.key(id, end);
        long emitted = 0;
        for (int i = BigWigIndex.firstGreater(index.maximumEnd(), lower); i < index.blocks().size(); i++) {
            var block = index.blocks().get(i);
            if (block.start() >= upper) break;
            if (block.end() <= lower) continue;
            ByteBuffer data = indexReader.unpack(block);
            while (data.hasRemaining()) emitted += section(data, id, chromosome, start, end, name, output);
        }
        return emitted;
    }

    private long section(ByteBuffer data, int id, String chromosome, long start, long end, String name, Writer out) throws IOException {
        if (data.remaining() < 24) throw new IOException("Truncated BigWig section header");
        int storedId = data.getInt();
        var storedChromosome = reader.chromosomes.get(storedId);
        long lower = reader.u32(data), upper = reader.u32(data), step = reader.u32(data), span = reader.u32(data);
        int type = Byte.toUnsignedInt(data.get());
        data.get();
        int count = Short.toUnsignedInt(data.getShort());
        if (type < 1 || type > 3 || storedChromosome == null || lower > upper)
            throw new IOException("Invalid BigWig section type, chromosome or bounds");
        int bytes = count * (16 - 4 * type);
        if (data.remaining() < bytes) throw new IOException("Truncated BigWig section values");
        if (storedId != id) {
            data.position(data.position() + bytes);
            return 0;
        }
        if (name == null && type == 1) out.write("#bedGraph section " + chromosome + ":" + lower + "-" + upper + "\n");
        if (name == null && type == 2) out.write("variableStep chrom=" + chromosome + " span=" + span + "\n");
        int emitted = 0;
        for (int i = 0; i < count; i++) {
            long left = type == 3 ? lower + i * step : reader.u32(data);
            long right = type == 1 ? reader.u32(data) : left + span;
            float value = data.getFloat();
            if (Math.max(start, left) >= Math.min(end, right)) continue;
            if (type == 1) out.write(chromosome + "\t" + left + "\t" + right + "\t");
            if (type == 2) out.write((left + 1) + "\t");
            if (name != null) out.write(name + "\t");
            else if (type == 3 && emitted == 0)
                out.write("fixedStep chrom=" + chromosome + " start=" + (left + 1) + " step=" + step + " span=" + span + "\n");
            out.write(number(value));
            out.write('\n');
            emitted++;
        }
        return emitted;
    }

    private String number(float value) {
        int bits = Float.floatToRawIntBits(value);
        int slot = (bits ^ (bits >>> 16)) & (cachedBits.length - 1);
        if (cachedText[slot] == null || bits != cachedBits[slot]) {
            cachedBits[slot] = bits;
            cachedText[slot] = format(value);
        }
        return cachedText[slot];
    }

    /** The C default %g format has six significant digits, round-to-even and a signed exponent. */
    static String format(float value) {
        if (Float.isNaN(value)) return Float.floatToRawIntBits(value) < 0 ? "-nan" : "nan";
        return format((double)value);
    }

    static String format(double value) {
        boolean negative = Double.doubleToRawLongBits(value) < 0;
        if (Double.isNaN(value)) return negative ? "-nan" : "nan";
        if (Double.isInfinite(value)) return negative ? "-inf" : "inf";
        if (value == 0) return negative ? "-0" : "0";
        BigDecimal rounded = new BigDecimal(value, SIX_DIGITS).stripTrailingZeros();
        int exponent = rounded.precision() - rounded.scale() - 1;
        if (exponent >= -4 && exponent < 6) return rounded.toPlainString();
        int absolute = Math.abs(exponent);
        return rounded.scaleByPowerOfTen(-exponent).toPlainString() + (exponent < 0 ? "e-" : "e+")
            + (absolute < 10 ? "0" : "") + absolute;
    }

    @Override public void close() throws IOException { channel.close(); }
}
