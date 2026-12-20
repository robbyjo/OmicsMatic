/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.BinningIndexContent;
import htsjdk.samtools.util.BlockCompressedInputStream;
import htsjdk.samtools.util.BlockCompressedOutputStream;
import htsjdk.tribble.Feature;
import htsjdk.tribble.index.tabix.TabixFormat;
import htsjdk.tribble.index.tabix.TabixIndex;
import htsjdk.tribble.index.tabix.TabixIndexCreator;
import htsjdk.tribble.util.LittleEndianOutputStream;
import java.io.*;
import java.nio.ByteBuffer;
import java.nio.charset.*;
import java.nio.file.*;
import java.security.*;
import java.util.*;
import java.util.regex.Pattern;

/** BGZF and TBI for pre-sorted human array VCFs. Preserves the exact input bytes. */
final class ArrayVcfIndex {
    record Stats(long records, int contigs) {}
    private record Span(String getContig, int getStart, int getEnd) implements Feature {}
    private record Probe(int base, long offset) {}
    private static final int MAX = 1 << 29;
    private static final String COLUMNS = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO";
    private static final Pattern BASES = Pattern.compile("[ACGTNacgtn]+");
    private static final Pattern KEY = Pattern.compile("[A-Za-z_][A-Za-z0-9_.]*|1000G");
    private static final Pattern QUALITY = Pattern.compile(
            "\\+?(?:[0-9]+(?:\\.[0-9]*)?|\\.[0-9]+)(?:[eE][+-]?[0-9]+)?");

    private final TabixIndexCreator creator = new TabixIndexCreator(TabixFormat.VCF);
    private final Map<String,Probe> first = new LinkedHashMap<>(), farthest = new HashMap<>();
    private int columns, previous;
    private long line, records;
    private String contig;

    private ArrayVcfIndex() {}

    static Stats build(Path input, Path outputGz, Path indexTbi) throws IOException {
        if (outputGz.toAbsolutePath().normalize().equals(indexTbi.toAbsolutePath().normalize())
                || Files.exists(outputGz,LinkOption.NOFOLLOW_LINKS) || Files.exists(indexTbi,LinkOption.NOFOLLOW_LINKS))
            throw new IOException("Choose two distinct, new BGZF and TBI paths.");
        try {
            return new ArrayVcfIndex().write(input,outputGz,indexTbi);
        } catch (RuntimeException ex) {
            throw new IOException("Cannot create or verify the sorted VCF index.",ex);
        }
    }

    private Stats write(Path input, Path gz, Path tbi) throws IOException {
        MessageDigest digest;
        try { digest = MessageDigest.getInstance("SHA-256"); }
        catch (NoSuchAlgorithmException impossible) { throw new AssertionError(impossible); }
        TabixIndex index;
        try (var in = new DigestInputStream(Files.newInputStream(input),digest);
             var file = Files.newOutputStream(gz,StandardOpenOption.CREATE_NEW);
             var bg = new BlockCompressedOutputStream(file,gz)) {
            var row = new Row();
            byte[] buffer = new byte[64 * 1024];
            for (int n; (n = in.read(buffer)) != -1;) {
                int start = 0;
                for (int i = 0; i < n; i++) {
                    if (buffer[i] != '\n') continue;
                    row.write(buffer,start,i + 1 - start);
                    row.emit(bg);
                    start = i + 1;
                }
                row.write(buffer,start,n - start);
            }
            if (row.size() > 0) row.emit(bg);
            if (columns == 0) throw new IOException("Supply a plain VCF with a #CHROM header.");
            // End the final virtual chunk at the start of the empty BGZF terminator.
            bg.flush();
            index = records == 0 ? new TabixIndex(TabixFormat.VCF,List.of(),new BinningIndexContent[0])
                    : (TabixIndex)creator.finalizeIndex(bg.getFilePointer());
        }
        try (var file = Files.newOutputStream(tbi,StandardOpenOption.CREATE_NEW);
             var out = new LittleEndianOutputStream(new BlockCompressedOutputStream(file,tbi))) {
            index.write(out);
        }
        byte[] expected = digest.digest();
        try (var bg = new BlockCompressedInputStream(gz.toFile())) {
            bg.setCheckCrcs(true);
            byte[] buffer = new byte[64 * 1024];
            for (int n; (n = bg.read(buffer)) != -1;) digest.update(buffer,0,n);
        }
        if (!MessageDigest.isEqual(expected,digest.digest()))
            throw new IOException("BGZF readback differs from the original VCF.");
        try (var bg = new BlockCompressedInputStream(tbi.toFile())) {
            bg.setCheckCrcs(true);
            TabixIndex stored = new TabixIndex(bg);
            if (!stored.getFormatSpec().equals(TabixFormat.VCF)
                    || !stored.getSequenceNames().equals(List.copyOf(first.keySet())))
                throw new IOException("TBI readback differs from the VCF contigs or format.");
            for (String name : first.keySet()) {
                check(stored,name,first.get(name));
                check(stored,name,farthest.get(name));
            }
        }
        return new Stats(records,first.size());
    }

    private static void check(TabixIndex index, String name, Probe probe) throws IOException {
        for (var b : index.getBlocks(name,probe.base,probe.base))
            if (Long.compareUnsigned(b.getStartPosition(),probe.offset) <= 0
                    && Long.compareUnsigned(probe.offset,b.getEndPosition()) < 0) return;
        throw new IOException("TBI query missed the expected VCF record at " + name + ":" + probe.base);
    }

    // Buffer one complete record, including any original line ending. Decode strictly
    // for validation only, even when a UTF-8 character crosses input or BGZF blocks.
    private final class Row extends ByteArrayOutputStream {
        private final CharsetDecoder decoder = StandardCharsets.UTF_8.newDecoder();
        void emit(BlockCompressedOutputStream bg) throws IOException {
            line++;
            int end = count;
            if (end > 0 && buf[end-1] == '\n') {
                end--;
                if (end > 0 && buf[end-1] == '\r') end--;
            }
            String text;
            try { text = decoder.decode(ByteBuffer.wrap(buf,0,end)).toString(); }
            catch (CharacterCodingException e) { throw bad("Expected plain UTF-8 VCF text"); }
            if (text.isEmpty() || text.chars().anyMatch(c -> (c != '\t' && Character.isISOControl(c))
                    || c == '\ufeff' || c == '\u2028' || c == '\u2029'))
                throw bad("Empty row or invalid control character");
            if (columns == 0) header(text);
            else variant(text,bg.getFilePointer());
            writeTo(bg);
            reset();
        }
    }

    private IOException bad(String message) {
        return new IOException(message + " at VCF line " + line + ".");
    }

    private void header(String text) throws IOException {
        if (line == 1) {
            if (!Set.of("##fileformat=VCFv4.1","##fileformat=VCFv4.2","##fileformat=VCFv4.3").contains(text))
                throw bad("Require uncompressed VCFv4.1, VCFv4.2 or VCFv4.3");
        } else if (text.startsWith("##")) {
            int equals = text.indexOf('=');
            if (equals < 3 || equals == text.length()-1 || text.startsWith("##fileformat=")
                    || text.indexOf('\t') >= 0 || text.substring(2,equals).chars().anyMatch(Character::isWhitespace))
                throw bad("Malformed or repeated VCF metadata declaration");
        } else if (text.equals(COLUMNS)) columns = 8;
        else {
            if (!text.startsWith(COLUMNS + "\tFORMAT\t")) throw bad("Invalid #CHROM header");
            String[] names = text.split("\t",-1);
            var seen = new HashSet<String>();
            for (int i = 9; i < names.length; i++)
                if (names[i].isBlank() || names[i].chars().anyMatch(Character::isWhitespace) || !seen.add(names[i]))
                    throw bad("Missing, invalid or duplicate sample name");
            columns = names.length;
        }
    }

    private void variant(String text, long offset) throws IOException {
        if (text.startsWith("#") || text.chars().anyMatch(c -> c != '\t' && Character.isWhitespace(c)))
            throw bad("Unexpected header or whitespace in a variant");
        String[] f = text.split("\t",10);
        if (f.length != Math.min(10,columns)) throw bad("Wrong number of VCF fields");
        for (String value : f) if (value.isEmpty()) throw bad("Empty VCF field");
        String name = f[0];
        if (name.equals(".") || name.chars().anyMatch(c -> c < 33 || c > 126 || c == ':'))
            throw bad("Invalid TBI contig name");
        int pos = coordinate(f[1],"POS");
        if (!name.equals(contig)) {
            if (first.putIfAbsent(name,new Probe(pos,offset)) != null) throw bad("Contig appears in disjoint blocks");
            contig = name;
            previous = 0;
        }
        if (pos < previous) throw bad("VCF positions are not sorted");
        previous = pos;
        if (!f[2].equals(".")) {
            var ids = new HashSet<String>();
            for (String id : f[2].split(";",-1))
                if (id.isEmpty() || id.equals(".") || !ids.add(id)) throw bad("Invalid variant ID list");
        }
        if (!BASES.matcher(f[3]).matches()) throw bad("Expected literal REF allele");
        var alleles = new HashSet<String>();
        alleles.add(f[3].toUpperCase(Locale.ROOT));
        for (String alt : f[4].split(",",-1))
            if (!BASES.matcher(alt).matches() || !alleles.add(alt.toUpperCase(Locale.ROOT)))
                throw bad("Expected distinct literal ALT alleles");
        if (!f[5].equals(".") && (!QUALITY.matcher(f[5]).matches() || !Double.isFinite(Double.parseDouble(f[5]))))
            throw bad("Invalid QUAL");
        if (!f[6].equals(".") && !f[6].equals("PASS")) {
            var filters = new HashSet<String>();
            for (String filter : f[6].split(";",-1))
                if (filter.isEmpty() || filter.equals(".") || filter.equals("0") || filter.equals("PASS")
                        || !filters.add(filter)) throw bad("Invalid FILTER");
        }
        if (f[3].length() > MAX - pos + 1) throw bad("REF span exceeds TBI coordinate limit");
        int end = endpoint(f[7],pos + f[3].length() - 1);
        if (columns > 8) samples(f[8],f[9],alleles.size());
        Probe high = farthest.get(name);
        if (high == null || high.base <= end) farthest.put(name,new Probe(end,offset));
        creator.addFeature(new Span(contig,pos,end),offset);
        records++;
    }

    private int coordinate(String token, String key) throws IOException {
        if (!token.isEmpty() && token.chars().allMatch(c -> c >= '0' && c <= '9')) {
            try {
                int n = Integer.parseInt(token);
                if (n >= 1 && n <= MAX) return n;
            } catch (NumberFormatException ignored) { }
        }
        throw bad("Expected " + key + " in 1..536870912");
    }

    private int endpoint(String info, int end) throws IOException {
        if (info.equals(".")) return end;
        var seen = new HashSet<String>();
        for (String item : info.split(";",-1)) {
            int eq = item.indexOf('=');
            String key = eq < 0 ? item : item.substring(0,eq);
            if (!KEY.matcher(key).matches() || !seen.add(key) || eq == item.length()-1)
                throw bad("Invalid or repeated INFO field");
            if (key.equals("END")) {
                if (eq < 0) throw bad("Missing INFO/END value");
                int declared = coordinate(item.substring(eq+1),"INFO/END");
                if (declared < end) throw bad("INFO/END precedes the REF endpoint");
                end = declared;
            }
        }
        return end;
    }

    private void samples(String format, String values, int alleleCount) throws IOException {
        String[] keys = format.split(":",-1);
        var seen = new HashSet<String>();
        for (int i = 0; i < keys.length; i++)
            if (!KEY.matcher(keys[i]).matches() || !seen.add(keys[i]) || (i > 0 && keys[i].equals("GT")))
                throw bad("Invalid FORMAT keys or GT order");
        boolean gt = keys[0].equals("GT");
        int start = 0, column = 9;
        for (int i = 0; i <= values.length(); i++) {
            if (i < values.length() && values.charAt(i) != '\t') continue;
            if (column++ >= columns || start == i) throw bad("Extra or empty sample");
            int fields = 1, fieldStart = start;
            for (int j = start; j <= i; j++) {
                if (j < i && values.charAt(j) != ':') continue;
                if (j == fieldStart || fields > keys.length) throw bad("Empty or extra sample field");
                if (gt && fields == 1) genotype(values,fieldStart,j,alleleCount);
                fieldStart = j + 1;
                fields++;
            }
            start = i + 1;
        }
        if (column != columns) throw bad("Missing sample columns");
    }

    private void genotype(String values, int start, int end, int alleleCount) throws IOException {
        for (int i = start; i <= end; i++) {
            if (i < end && values.charAt(i) != '/' && values.charAt(i) != '|') continue;
            if (i == start) throw bad("Missing GT allele");
            if (i != start + 1 || values.charAt(start) != '.') {
                long index = 0;
                for (int j = start; j < i; j++) {
                    char c = values.charAt(j);
                    if (c < '0' || c > '9') throw bad("Invalid GT allele");
                    index = index * 10 + c - '0';
                    if (index >= alleleCount) throw bad("GT allele index outside REF and ALT");
                }
            }
            start = i + 1;
        }
    }
}
