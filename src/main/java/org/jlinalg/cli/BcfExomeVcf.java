/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedReader;
import java.io.IOException;
import java.nio.file.Path;
import java.util.HashSet;
import java.util.List;
import java.util.Set;
import java.util.regex.Pattern;

/** Streaming biallelic autosomal VCF projection. Arrays are reused by next(). */
final class BcfExomeVcf implements AutoCloseable {
    private static final String COLUMNS = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t";
    private static final Pattern AUTOSOME = Pattern.compile("(?:chr)?(?:[1-9]|1[0-9]|2[0-2])");
    private static final Pattern BASES = Pattern.compile("[ACGT]+");
    private static final Pattern ID = Pattern.compile("[!-~&&[^,;=<>]]+");
    private static final Pattern FORMAT = Pattern.compile("[A-Za-z_][A-Za-z0-9_.]*");
    private static final Pattern QUAL = Pattern.compile("(?:[0-9]+(?:\\.[0-9]*)?|\\.[0-9]+)(?:[eE][-+]?[0-9]+)?");
    private static final Pattern BUILD37 = Pattern.compile("(?i)(?:grch37|hg19|hs37d5|(?<![a-z0-9])b37)(?![0-9])");
    private static final Pattern BUILD38 = Pattern.compile("(?i)(?:grch38|hg38|(?<![a-z0-9])b38)(?![0-9])");
    private static final String[] CALLS = {"0/0","0/1","0/.","1/0","1/1","1/.","./0","./1","./.",
                                           "0|0","0|1","0|.","1|0","1|1","1|.",".|0",".|1",".|."};

    final List<String> samples;
    final String[] gt;
    final int[] dp, refDepth, altDepth;
    String chrom, id, ref, alt;
    int pos;
    boolean snp;

    private final BufferedReader in;
    private final char[] buffer = new char[65536];
    private final StringBuilder row = new StringBuilder();
    private long line;
    private int cursor, limit, start, depthIndex, adIndex, fieldCount;
    private String format;

    BcfExomeVcf(Path file, String build) throws IOException {
        if (!"GRCh37".equals(build) && !"GRCh38".equals(build))
            throw new IOException("Supply --build GRCh37 or GRCh38.");
        in = FollowupSupport.textReader(file);
        try {
            samples = readHeader(build);
        } catch (IOException | RuntimeException e) {
            in.close();
            throw e;
        }
        int size = samples.size();
        gt = new String[size];
        dp = new int[size];
        refDepth = new int[size];
        altDepth = new int[size];
    }

    private IOException bad(String reason) { return new IOException("VCF line " + line + ". " + reason); }

    // readLine() would treat a stray carriage return in a cell as a new record.
    private boolean readRow() throws IOException {
        line++;
        row.setLength(0);
        start = 0;
        while (true) {
            if (cursor == limit) {
                int n = in.read(buffer);
                if (n < 0) {
                    if (!row.isEmpty() && row.charAt(row.length()-1) == '\r') throw bad("Bare carriage return.");
                    return !row.isEmpty();
                }
                limit = n;
                cursor = 0;
            }
            int from = cursor;
            while (cursor < limit && buffer[cursor] != '\n') {
                char ch = buffer[cursor++];
                if (ch == '\r') {
                    if (cursor < limit && buffer[cursor] != '\n') throw bad("Bare carriage return.");
                } else if ((ch < ' ' && ch != '\t') || ch == 127 || ch == '\ufffd') {
                    throw bad("Invalid character in VCF.");
                }
            }
            if (!row.isEmpty() && row.charAt(row.length()-1) == '\r' && from < cursor)
                throw bad("Bare carriage return.");
            row.append(buffer,from,cursor-from);
            if (cursor < limit) {
                cursor++;
                if (!row.isEmpty() && row.charAt(row.length()-1) == '\r') row.setLength(row.length()-1);
                return true;
            }
        }
    }

    private List<String> readHeader(String build) throws IOException {
        if (!readRow() || !row.toString().matches("##fileformat=VCFv4\\.[0-5]"))
            throw bad("Expected a VCF 4 fileformat header.");
        Pattern wrong = build.equals("GRCh37") ? BUILD38 : BUILD37;
        while (readRow()) {
            String s = row.toString();
            if (s.startsWith("##fileformat=")) throw bad("Duplicate VCF fileformat header.");
            if (s.startsWith("##")) {
                if ((s.startsWith("##reference=") || s.startsWith("##assembly=") || s.startsWith("##contig="))
                        && wrong.matcher(s).find()) throw bad("Header conflicts with --build.");
                continue;
            }
            if (!s.startsWith(COLUMNS)) throw bad("Expected the VCF #CHROM header and sample columns.");
            List<String> names = List.of(s.substring(COLUMNS.length()).split("\t",-1));
            Set<String> seen = new HashSet<>();
            for (String name : names) {
                if (name.equals(".") || !ID.matcher(name).matches()) throw bad("Invalid sample ID.");
                if (!seen.add(name)) throw bad("Duplicate sample ID.");
            }
            return names;
        }
        throw bad("Missing #CHROM header.");
    }

    private String column() throws IOException {
        int end = row.indexOf("\t",start);
        if (end <= start) throw bad("Missing VCF column.");
        String value = row.substring(start,end);
        start = end+1;
        return value;
    }

    boolean next() throws IOException {
        if (!readRow()) return false;
        chrom = column();
        if (!AUTOSOME.matcher(chrom).matches()) throw bad("Supply only autosomal 1 to 22 or chr1 to chr22 records.");
        int end = row.indexOf("\t",start);
        if (end <= start) throw bad("Missing POS.");
        pos = number(start,end);
        start = end+1;
        id = column();
        if (!id.equals(".")) {
            Set<String> seen = new HashSet<>();
            for (String name : id.split(";",-1)) {
                if (name.equals(".") || !ID.matcher(name).matches() || !seen.add(name)) throw bad("Invalid variant ID.");
            }
        }
        ref = column();
        alt = column();
        if (pos < 1 || (long)pos + ref.length() - 1 > (1L << 29)) throw bad("Position outside TBI range.");
        snp = ref.length() == 1 && alt.length() == 1;
        if (ref.equals(alt) || !BASES.matcher(ref).matches() || !BASES.matcher(alt).matches()
                || !snp && (Math.min(ref.length(),alt.length()) != 1 || ref.charAt(0) != alt.charAt(0)))
            throw bad("Supply normalized biallelic SNPs or anchored simple indels.");
        String qual = column();
        if (!qual.equals(".") && (!QUAL.matcher(qual).matches() || !Double.isFinite(Double.parseDouble(qual))))
            throw bad("Invalid QUAL.");
        String filter = column();
        if (!filter.equals(".") && !filter.equals("PASS")) throw bad("Prefilter failed sites before QC.");
        int infoEnd = row.indexOf("\t",start);
        if (infoEnd <= start) throw bad("Missing INFO.");
        start = infoEnd+1;
        String keys = column();
        if (!keys.equals(format)) parseFormat(keys);
        for (int sample=0; sample<samples.size(); sample++) parseSample(sample);
        if (start != row.length()+1) throw bad("Too many sample columns.");
        return true;
    }

    private void parseFormat(String keys) throws IOException {
        String[] parts = keys.split(":",-1);
        if (!parts[0].equals("GT")) throw bad("FORMAT must begin with GT.");
        depthIndex = adIndex = -1;
        Set<String> seen = new HashSet<>();
        for (int i=0; i<parts.length; i++) {
            String k = parts[i];
            if (!FORMAT.matcher(k).matches() || !seen.add(k)) throw bad("Invalid or duplicate FORMAT key.");
            if (k.equals("DP")) depthIndex = i;
            if (k.equals("AD")) adIndex = i;
        }
        if (depthIndex < 0 || adIndex < 0) throw bad("Require FORMAT/DP and FORMAT/AD at every site.");
        fieldCount = parts.length;
        format = keys;
    }

    // Scan each sample once, without splitting every field into a separate String.
    private void parseSample(int sample) throws IOException {
        dp[sample] = refDepth[sample] = altDepth[sample] = -1;
        int key = 0, comma = -1;
        if (start >= row.length()) throw bad("Missing sample column.");
        for (int i=start; i<=row.length(); i++) {
            char ch = i == row.length() ? '\t' : row.charAt(i);
            if (ch != '\t' && ch != ':') {
                if (ch == ' ') throw bad("Unexpected space in sample.");
                if (ch == ',' && key == adIndex) {
                    if (comma >= 0) throw bad("Expected two AD entries.");
                    comma = i;
                }
                continue;
            }
            if (i == start || key >= fieldCount) throw bad("Empty or excess FORMAT value.");
            if (key == 0) gt[sample] = genotype(start,i);
            else if (key == depthIndex) dp[sample] = number(start,i);
            else if (key == adIndex && !(i == start+1 && row.charAt(start) == '.')) {
                if (comma <= start || comma == i-1) throw bad("Expected ref,alt depths in AD.");
                refDepth[sample] = number(start,comma);
                altDepth[sample] = number(comma+1,i);
            }
            start = i+1;
            if (ch == '\t') return;
            key++;
        }
    }

    private int number(int from, int to) throws IOException {
        if (to == from+1 && row.charAt(from) == '.') return -1;
        int value = 0;
        for (int i=from; i<to; i++) {
            int digit = row.charAt(i)-'0';
            if (digit < 0 || digit > 9 || value > (Integer.MAX_VALUE-digit)/10)
                throw bad("Expected nonnegative integer within 32-bit range.");
            value = value*10+digit;
        }
        return value;
    }

    private String genotype(int from, int to) throws IOException {
        if (to == from+1 && row.charAt(from) == '.') return ".";
        if (to != from+3 || (row.charAt(from+1) != '/' && row.charAt(from+1) != '|'))
            throw bad("Expected biallelic diploid GT or missing call.");
        return CALLS[(row.charAt(from+1) == '|' ? 9 : 0) + 3*allele(row.charAt(from)) + allele(row.charAt(from+2))];
    }

    private int allele(char ch) throws IOException {
        return switch (ch) {
            case '0' -> 0;
            case '1' -> 1;
            case '.' -> 2;
            default -> throw bad("GT allele out of range.");
        };
    }

    public void close() throws IOException { in.close(); }
}
