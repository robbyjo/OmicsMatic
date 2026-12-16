/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedReader;
import java.io.IOException;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.List;
import java.util.regex.Pattern;

/** Two sequential passes allow an rsID anywhere in a compressed reference without retaining chromosome genotypes. */
final class LdlinkrProxyVcf implements AutoCloseable {
    private static final Pattern BASES = Pattern.compile("[ACGTN]+");
    private static final String FIXED = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t";

    record Marker(String chromosome, int position, String id, String ref, String alt, int formatStart,
                  boolean upstreamExcluded) {
        String coordinate() { return "chr" + chromosome + ":" + position; }
        boolean matches(String query) {
            if (query.startsWith("chr")) return query.equals(coordinate());
            return id.equals(query) || (id.indexOf(';') >= 0 && Arrays.asList(id.split(";")).contains(query));
        }
        boolean biallelic() {
            return !upstreamExcluded && BASES.matcher(ref).matches() && !alt.isEmpty() && !alt.equals(".")
                    && alt.indexOf(',') < 0 && !ref.equals(alt);
        }
        String label(boolean alternate) {
            String allele = alternate ? alt : ref;
            return ref.length() == 1 && alt.length() == 1 ? allele : allele.length() == 1 ? "-" : allele.substring(1);
        }
    }

    record Site(Marker variant, byte[] genotypes, String[] phaseSets) {}

    final BufferedReader reader;
    final int[] selected;
    final String[] names;
    private String line;

    LdlinkrProxyVcf(Path vcf, Path panel, String pop, String build) throws IOException {
        reader = FollowupSupport.textReader(vcf);
        try {
            String header = reader.readLine();
            while (header != null && header.startsWith("##")) {
                if (header.startsWith("##reference=") || (header.startsWith("##contig=") && header.contains("assembly=")))
                    LdlinkrHap.checkBuild(header, build);
                header = reader.readLine();
            }
            if (header == null || !header.startsWith(FIXED)) throw new IOException("Expected a VCF header with genotype samples");
            String[] fields = header.split("\t", -1);
            names = Arrays.copyOfRange(fields, 9, fields.length);
            selected = LdlinkrPanel.select(panel, pop, names);
        } catch (IOException | RuntimeException e) {
            reader.close();
            throw e;
        }
    }

    Marker next() throws IOException {
        line = reader.readLine();
        if (line == null) return null;
        int[] start = new int[9];
        for (int i = 1; i <= 8; i++) {
            int tab = line.indexOf('\t', start[i-1]);
            if (tab < 0) throw new IOException("Malformed VCF record");
            start[i] = tab + 1;
        }
        String chr = line.substring(0, start[1]-1);
        if (chr.startsWith("chr")) chr = chr.substring(3);
        int pos = Integer.parseInt(line, start[1], start[2]-1, 10);
        if (pos < 1 || chr.isEmpty()) throw new IOException("Invalid VCF chromosome or position");
        return new Marker(chr, pos, line.substring(start[2],start[3]-1), line.substring(start[3],start[4]-1),
                line.substring(start[4],start[5]-1), start[8], line.contains("END"));
    }

    enum Operation { PROXY, PAIR, MATRIX }
    long referenceCallsExcluded;

    Site decode(Marker marker) throws IOException {
        return decode(marker, Operation.PROXY);
    }

    Site decode(Marker marker, Operation operation) throws IOException {
        int formatEnd = line.indexOf('\t', marker.formatStart);
        if (formatEnd < 0) throw new IOException("Missing VCF sample columns at " + marker.coordinate());
        String format = line.substring(marker.formatStart, formatEnd);
        int gt = 0, ps = -1;
        if (!format.equals("GT")) {
            List<String> fields = Arrays.asList(format.split(":", -1));
            gt = fields.indexOf("GT");
            ps = fields.indexOf("PS");
            if (gt < 0 || fields.lastIndexOf("GT") != gt || ps != fields.lastIndexOf("PS"))
                throw new IOException("Expected a single GT and at most one PS in FORMAT at " + marker.coordinate());
        }
        byte[] calls = new byte[selected.length];
        String[] phaseSets = ps < 0 ? null : new String[selected.length];
        int start = formatEnd + 1, candidate = 0;
        for (int sample = 0; sample < names.length; sample++) {
            int end = line.indexOf('\t', start);
            if (end < 0) end = line.length();
            if (candidate < selected.length && selected[candidate] == sample) {
                int from = fieldStart(start, end, gt);
                int to = from;
                while (to < end && line.charAt(to) != ':') to++;
                calls[candidate] = operation == Operation.PROXY ? genotype(from, to, marker, names[sample])
                        : referenceGenotype(from, to, marker, names[sample], operation);
                if (ps >= 0) {
                    int p = fieldStart(start, end, ps);
                    int q = p;
                    while (q < end && line.charAt(q) != ':') q++;
                    if (p < q && !(q == p+1 && line.charAt(p) == '.')) phaseSets[candidate] = line.substring(p,q);
                }
                candidate++;
            }
            if ((end == line.length()) != (sample == names.length-1))
                throw new IOException("VCF sample count differs from header at " + marker.coordinate());
            start = end + 1;
        }
        return new Site(marker, calls, phaseSets);
    }

    private int fieldStart(int from, int end, int index) {
        int p = from;
        for (int i = 0; i < index; i++) {
            while (p < end && line.charAt(p) != ':') p++;
            if (p < end) p++;
        }
        return p;
    }

    // LDpair recognizes six called GT encodings plus ./., or a haploid dot.
    // LDmatrix substitutes two missing copies for other GT strings.
    private byte referenceGenotype(int from, int to, Marker marker, String sample, Operation operation) throws IOException {
        int length = to - from;
        if (length == 1 && allele(line.charAt(from)) >= 0)
            return genotype(from, to, marker, sample);
        if (length == 3 && line.startsWith("./.", from)) return 0;
        if (length == 3 && line.charAt(from+1) == '|' && allele(line.charAt(from)) > 0 && allele(line.charAt(from+2)) > 0)
            return genotype(from, to, marker, sample);
        if (operation == Operation.MATRIX) {
            referenceCallsExcluded++;
            return 0;
        }
        throw new IOException("LDpair requires jointly phased diploid or haploid GT for " + sample + " at " + marker.coordinate()
                + ". Use ./., or a haploid dot, for a fully missing call");
    }

    // Each allele occupies two bits: 0 means absent, 1 means REF, 2 means ALT.
    private byte genotype(int from, int to, Marker marker, String sample) throws IOException {
        int n = to - from;
        if (n == 1) {
            int first = allele(line.charAt(from));
            if (first >= 0) return (byte)(first << 2);
        } else if (n == 3) {
            int first = allele(line.charAt(from)), second = allele(line.charAt(from+2));
            char separator = line.charAt(from+1);
            if (first >= 0 && second >= 0 && (separator == '|' || (separator == '/' && first == second)))
                return (byte)(16 | (first << 2) | second);
        }
        throw new IOException("Unsupported or unphased GT in selected sample " + sample + " at " + marker.coordinate()
                + ". Supply phased biallelic calls, haploid calls or explicit missing alleles");
    }

    private static int allele(char a) {
        return a == '.' ? 0 : a == '0' ? 1 : a == '1' ? 2 : -1;
    }

    static LdlinkrProxyStats compare(Site query, Site proxy) throws IOException {
        long[] counts = new long[4];
        for (int i = 0; i < query.genotypes.length; i++) {
            int a = (query.genotypes[i] >> 2) & 3, b = query.genotypes[i] & 3;
            int c = (proxy.genotypes[i] >> 2) & 3, d = proxy.genotypes[i] & 3;
            if (a != b && c != d && (query.genotypes[i] & proxy.genotypes[i] & 16) != 0
                    && (query.phaseSets != null || proxy.phaseSets != null)) {
                String x = query.phaseSets == null ? null : query.phaseSets[i];
                String y = proxy.phaseSets == null ? null : proxy.phaseSets[i];
                if (!java.util.Objects.equals(x,y)) throw new IOException("Inconsistent phase sets between "
                        + query.variant.coordinate() + " and " + proxy.variant.coordinate() + ". Supply a jointly phased reference");
            }
            if (a > 0 && c > 0) counts[2*(a-1) + c-1]++;
            if (b > 0 && d > 0) counts[2*(b-1) + d-1]++;
        }
        return LdlinkrProxyStats.fromCounts(counts[0], counts[1], counts[2], counts[3]);
    }

    @Override public void close() throws IOException {
        reader.close();
    }
}
