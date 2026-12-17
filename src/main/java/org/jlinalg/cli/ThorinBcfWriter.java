/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.util.BlockCompressedOutputStream;
import java.io.BufferedReader;
import java.io.ByteArrayOutputStream;
import java.io.DataOutputStream;
import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.StandardOpenOption;
import java.util.HashSet;
import java.util.regex.Pattern;

/** Writes BGZF-compressed BCF 2.2 for ThorinCli's single-autosome, diploid GT scaffold only. */
final class ThorinBcfWriter {
    private static final String VERSION = "##fileformat=VCFv4.2";
    private static final Pattern CONTIG = Pattern.compile("##contig=<ID=((?:chr)?(?:[1-9]|1[0-9]|2[0-2]))>");
    private static final String GT = "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\"";
    private static final String COLUMNS = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t";

    private ThorinBcfWriter() { }

    static void write(Path vcf, Path bcf) throws IOException {
        boolean created = false;
        try (var in = Files.newBufferedReader(vcf);
             var raw = Files.newOutputStream(bcf, StandardOpenOption.CREATE_NEW)) {
            created = true;
            try (var out = new DataOutputStream(new BlockCompressedOutputStream(raw, bcf))) {
                encode(in, out);
            }
        } catch (IOException | RuntimeException e) {
            if (created) {
                try { Files.deleteIfExists(bcf); }
                catch (IOException cleanup) { e.addSuppressed(cleanup); }
            }
            throw e;
        }
    }

    private static void encode(BufferedReader in, DataOutputStream out) throws IOException {
        String version = in.readLine(), contig = in.readLine(), format = in.readLine(), columns = in.readLine();
        var match = CONTIG.matcher(contig == null ? "" : contig);
        if (!VERSION.equals(version) || !match.matches() || !(GT + ">").equals(format)
                || columns == null || !columns.startsWith(COLUMNS))
            throw new IOException("Expected the single-autosome GT-only THORIN scaffold header");
        String chr = match.group(1);
        String[] samples = columns.substring(COLUMNS.length()).split("\t", -1);
        if (samples.length > 0xffffff) throw new IOException("Too many THORIN samples for BCF");
        var names = new HashSet<String>();
        for (String sample : samples)
            if (!sample.matches("[^\\s;=\\p{Cntrl}]+") || !names.add(sample))
                throw new IOException("Invalid or duplicate THORIN scaffold sample");

        // Contigs have a separate dictionary. PASS occupies slot zero of the tag dictionary.
        byte[] header = (VERSION + "\n##FILTER=<ID=PASS,Description=\"All filters passed\",IDX=0>\n"
                + "##contig=<ID=" + chr + ",IDX=0>\n" + GT + ",IDX=1>\n" + columns + "\n\0")
                .getBytes(StandardCharsets.UTF_8);
        out.writeBytes("BCF\2\2");
        littleInt(out, header.length);
        out.write(header);

        var shared = new ByteArrayOutputStream();
        var fields = new DataOutputStream(shared);
        byte[] alleles = new byte[2 * samples.length];
        int previous = 0;
        String line;
        while ((line = in.readLine()) != null) {
            String[] f = line.split("\t", -1);
            if (f.length != 9 + samples.length || !chr.equals(f[0]) || !f[5].equals(".")
                    || !f[6].equals(".") || !f[7].equals(".") || !f[8].equals("GT"))
                throw new IOException("Expected a GT-only THORIN scaffold row after position " + previous);
            int bp;
            try { bp = Integer.parseInt(f[1]); }
            catch (NumberFormatException e) { throw new IOException("Invalid THORIN scaffold position", e); }
            if (bp <= previous) throw new IOException("Expected increasing positive THORIN positions at " + bp);
            previous = bp;
            if (f[3].equals(".") || f[4].equals(".") || f[3].equals(f[4]) || f[3].contains(",") || f[4].contains(","))
                throw new IOException("Expected two distinct THORIN alleles at " + bp);

            for (int i = 0; i < samples.length; i++) {
                String gt = f[9 + i];
                if (gt.length() != 3 || "01".indexOf(gt.charAt(0)) < 0 || "01".indexOf(gt.charAt(2)) < 0
                        || "/|".indexOf(gt.charAt(1)) < 0)
                    throw new IOException("Expected complete diploid THORIN GT at " + bp + " for " + samples[i]);
                // Only the second allele carries the separator bit, including for homozygotes.
                alleles[2 * i] = (byte) ((gt.charAt(0) - '0' + 1) << 1);
                alleles[2 * i + 1] = (byte) (((gt.charAt(2) - '0' + 1) << 1) | (gt.charAt(1) == '|' ? 1 : 0));
            }
            shared.reset();
            typedString(fields, f[2], true);
            int refLength = typedString(fields, f[3], false);
            typedString(fields, f[4], false);
            fields.writeByte(0); // empty FILTER vector (.), distinct from PASS
            littleInt(out, 24 + shared.size());
            littleInt(out, 3 + alleles.length);
            littleInt(out, 0); // contig index
            littleInt(out, bp - 1);
            littleInt(out, refLength);
            littleInt(out, 0x7f800001); // BCF missing float QUAL
            littleInt(out, 2 << 16); // two alleles, zero INFO fields
            littleInt(out, (1 << 24) | samples.length);
            shared.writeTo(out);
            out.writeByte(0x11); // typed int8 FORMAT key
            out.writeByte(1);    // GT
            out.writeByte(0x21); // two int8 per sample
            out.write(alleles);
        }
        if (previous == 0) throw new IOException("The THORIN scaffold contains no records");
    }

    private static int typedString(DataOutputStream out, String value, boolean id) throws IOException {
        if (value.isEmpty() || value.codePoints().anyMatch(c -> Character.isISOControl(c) || Character.isWhitespace(c)))
            throw new IOException("Invalid THORIN scaffold ID or allele");
        byte[] bytes = (id && value.equals(".") ? "" : value).getBytes(StandardCharsets.UTF_8);
        int n = bytes.length;
        if (n < 15) out.writeByte((n << 4) | 7);
        else {
            out.writeByte(0xf7);
            if (n <= Byte.MAX_VALUE) {
                out.writeByte(0x11);
                out.writeByte(n);
            } else if (n <= Short.MAX_VALUE) {
                out.writeByte(0x12);
                out.writeShort(Short.reverseBytes((short) n));
            } else {
                out.writeByte(0x13);
                littleInt(out, n);
            }
        }
        out.write(bytes);
        return n;
    }

    private static void littleInt(DataOutputStream out, int value) throws IOException {
        out.writeInt(Integer.reverseBytes(value));
    }
}
