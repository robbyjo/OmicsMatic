/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.StandardOpenOption;
import java.util.Arrays;
import java.util.Map;
import java.util.zip.GZIPOutputStream;
import org.apache.commons.compress.compressors.gzip.GzipCompressorInputStream;

/** P036 DuplexPipe bin/parse_pileup.py, revision e7bbb9e48c41ddec2a87db557f1d937bfd6d5042. */
final class DuplexPipeCounts {
    private static final String HEADER = "CHROM\tPOS\tREF\tALT\tREFS\tA\tC\tG\tT\tN\tDELS\tDEPTH\n";
    private final InputStream input;
    private final Writer output;
    private final byte[] buffer = new byte[65536];
    private final long[] frequency = new long[128];
    private int offset, limit, ch;
    private long rows, inputDepth, countedDepth, differences, zeros, indels, starts;

    private DuplexPipeCounts(InputStream input, Writer output) {
        this.input = input;
        this.output = output;
    }

    static Map<String,Long> count(Path input, Path output) throws IOException {
        boolean created = false;
        try (var raw = new BufferedInputStream(Files.newInputStream(input));
             var in = decoded(raw);
             var file = Files.newOutputStream(output, StandardOpenOption.CREATE_NEW)) {
            created = true;
            try (var writer = new BufferedWriter(new OutputStreamWriter(
                    new GZIPOutputStream(file, 65536), StandardCharsets.US_ASCII))) {
                return new DuplexPipeCounts(in, writer).run();
            }
        } catch (IOException | RuntimeException failure) {
            if (created) {
                try { Files.deleteIfExists(output); }
                catch (IOException cleanup) { failure.addSuppressed(cleanup); }
            }
            throw failure;
        }
    }

    private static InputStream decoded(BufferedInputStream raw) throws IOException {
        raw.mark(2);
        boolean gzip = raw.read() == 0x1f && raw.read() == 0x8b;
        raw.reset();
        return gzip ? GzipCompressorInputStream.builder().setInputStream(raw)
                .setDecompressConcatenated(true).get() : raw;
    }

    private Map<String,Long> run() throws IOException {
        output.write(HEADER);
        advance();
        while (ch != -1) {
            rows++;
            if (!printable()) throw error("expected a chromosome name");
            while (printable()) {
                output.write(ch);
                advance();
            }
            tab();
            if (number(true) == 0) throw error("expected a positive position");
            tab();
            if (!base()) throw error("expected a reference base");
            output.write(ch);
            advance();
            tab();
            // The study labels the unmodified input depth ALT.
            long depth = number(true);
            tab();
            readBases(depth);
            readQualities(depth);
            writeCounts(depth);
        }
        return Map.of("rows", rows, "input_depth", inputDepth, "counted_depth", countedDepth,
                "depth_mismatch_rows", differences, "zero_depth_rows", zeros,
                "indel_rows", indels, "start_marker_rows", starts);
    }

    // Consume even very deep loci without buffering the bases or qualities of a whole row.
    private void advance() throws IOException {
        if (offset == limit) {
            limit = input.read(buffer);
            if (limit < 0) {
                ch = -1;
                return;
            }
            offset = 0;
        }
        ch = buffer[offset++] & 255;
    }

    private boolean printable() { return ch >= '!' && ch <= '~'; }
    private boolean base() { return "ACMGRSVTWYHKDBNacmgrsvtwyhkdbn".indexOf(ch) >= 0; }
    private boolean digit() { return ch >= '0' && ch <= '9'; }

    private long number(boolean copy) throws IOException {
        if (!digit()) throw error("expected an unsigned integer");
        long n = 0;
        do {
            int d = ch - '0';
            if (n > (Long.MAX_VALUE - d) / 10) throw error("integer overflow");
            n = n * 10 + d;
            if (copy) output.write(ch);
            advance();
        } while (digit());
        return n;
    }

    private void tab() throws IOException {
        if (ch != '\t') throw error("expected six tab-separated columns for one sample");
        output.write('\t');
        advance();
    }

    private void tally() throws IOException {
        frequency[ch]++;
        advance();
    }

    private void readBases(long depth) throws IOException {
        Arrays.fill(frequency, 0);
        boolean hasIndel = false, hasStart = false;
        if (depth == 0) {
            if (ch != '*') throw error("expected * for zero-depth bases");
            tally(); // The literal '*' contributes to DELS even in a zero-depth row.
            zeros++;
        }
        for (long i = 0; i < depth; i++) {
            if (ch == '^') {
                hasStart = true;
                advance();
                if (!printable()) throw error("missing mapping quality after ^");
                tally();
            }
            if (!base() && ".,*#<>".indexOf(ch) < 0) throw error("invalid or incomplete read bases");
            tally();
            while (ch == '+' || ch == '-') {
                hasIndel = true;
                boolean insertion = ch == '+';
                advance();
                long length = number(false);
                if (length == 0) throw error("zero-length indel");
                for (long j = 0; j < length; j++) {
                    if (!base() && !(insertion && (ch == '*' || ch == '#')))
                        throw error("invalid or incomplete indel payload");
                    tally();
                }
            }
            if (ch == '$') advance();
        }
        if (ch != '\t') throw error("base observations differ from input depth");
        advance();
        if (hasIndel) indels++;
        if (hasStart) starts++;
    }

    private void readQualities(long depth) throws IOException {
        if (depth == 0) {
            if (ch != '*') throw error("expected * for zero-depth qualities");
            advance();
        }
        for (long i = 0; i < depth; i++) {
            if (!printable()) throw error("missing or invalid base qualities");
            advance();
        }
        if (ch == '\r') {
            advance();
            if (ch != '\n') throw error("expected LF after CR");
        }
        if (ch == '\n') advance();
        else if (ch != -1) throw error("extra qualities or columns, expected a single sample");
    }

    private void writeCounts(long depth) throws IOException {
        // Count literal characters, including indel payloads and any start quality characters.
        long refs = frequency['.'] + frequency[','];
        long a = frequency['A'] + frequency['a'];
        long c = frequency['C'] + frequency['c'];
        long g = frequency['G'] + frequency['g'];
        long t = frequency['T'] + frequency['t'];
        long n = frequency['N'] + frequency['n'];
        long counted = refs + a + c + g + t;
        output.write(refs + "\t" + a + "\t" + c + "\t" + g + "\t" + t + "\t" + n + "\t"
                + frequency['*'] + "\t" + counted + "\n");
        inputDepth = Math.addExact(inputDepth, depth);
        countedDepth = Math.addExact(countedDepth, counted);
        if (depth != counted) differences++;
    }

    private IOException error(String detail) {
        return new IOException("DuplexPipe mpileup line " + rows + ". " + detail
                + ". Check the original single-sample SAMtools mpileup.");
    }
}
