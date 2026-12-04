/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.math.BigDecimal;
import java.math.RoundingMode;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPInputStream;
import java.util.zip.GZIPOutputStream;

/** Streaming input and output checks for the Browning IBD segment formats. */
final class IbdSegments {
    private IbdSegments() {}
    record Cohort(Set<String> samples, String firstChrom) {}
    record Count(long rows, long eligible, long retained) {}

    static BufferedReader reader(Path file) throws IOException {
        var input = new BufferedInputStream(Files.newInputStream(file));
        try {
            input.mark(2);
            boolean gzip = input.read() == 31 && input.read() == 139;
            input.reset();
            return new BufferedReader(new InputStreamReader(gzip ? new GZIPInputStream(input) : input, StandardCharsets.UTF_8));
        } catch (IOException ex) { input.close(); throw ex; }
    }

    static Cohort cohort(Path vcf, Path exclude, boolean checkDiploid) throws IOException {
        Set<String> excluded = new HashSet<>();
        if (exclude != null) try (var lines = reader(exclude)) {
            String line;
            while ((line = lines.readLine()) != null) if (!line.isBlank()) excluded.add(line.trim());
        }
        try (var lines = reader(vcf)) {
            String line;
            do { line = lines.readLine(); } while (line != null && line.startsWith("##"));
            if (line == null || !line.startsWith("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"))
                throw new IOException("Supply a phased genotype VCF with sample columns");
            String[] header = line.split("\t",-1);
            Set<String> all = new HashSet<>(), kept = new HashSet<>();
            boolean[] included = new boolean[header.length-9];
            for (int i=9; i<header.length; i++) {
                if (header[i].isBlank() || !all.add(header[i])) throw new IOException("Blank or duplicate VCF sample");
                if (!excluded.contains(header[i])) { included[i-9]=true; kept.add(header[i]); }
            }
            if (kept.isEmpty()) throw new IOException("No samples remain after exclusion");
            line=lines.readLine();
            if (line==null || line.indexOf('\t')<1) throw new IOException("The VCF has no genotype records");
            String firstChrom=line.substring(0,line.indexOf('\t'));
            if (checkDiploid) do {
                // A single MAC threshold represents a MAF cutoff only if every analyzed site
                // has the same allele denominator. Check participating GTs before using it.
                int start=0;
                for (int i=0;i<header.length;i++) {
                    int end=line.indexOf('\t',start);
                    if (i==header.length-1 && end!=-1 || i<header.length-1 && end<0)
                        throw new IOException("VCF row width differs from the header");
                    if (end<0) end=line.length();
                    if (i==8 && !(line.startsWith("GT:",start) || (end-start==2 && line.startsWith("GT",start))))
                        throw new IOException("A diploid GT field is required for --min-maf");
                    if (i>=9 && included[i-9]) {
                        int allele=start;
                        while (allele<end && digit(line.charAt(allele))) allele++;
                        if (allele==start || allele>=end || line.charAt(allele)!='|') throw invalidGt();
                        int second=++allele;
                        while (allele<end && digit(line.charAt(allele))) allele++;
                        if (allele==second || allele<end && line.charAt(allele)!=':') throw invalidGt();
                    }
                    start=end+1;
                }
            } while ((line=lines.readLine())!=null);
            return new Cohort(kept,firstChrom);
        }
    }
    private static boolean digit(char c) { return c>='0' && c<='9'; }
    private static IOException invalidGt() {
        return new IOException("Frequency-to-count conversion requires complete phased diploid GTs. Check the input or supply a justified --min-mac directly without a MAF profile.");
    }
    static int mac(String frequency, int samples) {
        BigDecimal p = new BigDecimal(frequency);
        if (p.signum()<=0 || p.compareTo(new BigDecimal("0.5"))>0)
            throw new IllegalArgumentException("--min-maf must be positive and at most 0.5");
        return p.multiply(BigDecimal.valueOf(2L*samples)).setScale(0,RoundingMode.CEILING).intValueExact();
    }

    private static void validatePair(String[] f) throws IOException {
        if (f.length < 8 || f[0].isBlank() || f[2].isBlank() || f[4].isBlank()
                || !hap(f[1]) || !hap(f[3]) || f[0].equals(f[2]) && f[1].equals(f[3]))
            throw new IOException("Invalid pair of haplotypes in IBD table");
        int start = Integer.parseInt(f[5]), end = Integer.parseInt(f[6]);
        if (start<1 || end<start || !nonnegative(f[7])) throw new IOException("Invalid segment coordinates or cM length");
    }
    private static boolean hap(String value) { return value.equals("1") || value.equals("2"); }
    private static boolean nonnegative(String value) {
        double v = Double.parseDouble(value);
        return Double.isFinite(v) && v>=0;
    }

    static Count scan(Path file, Cohort cohort, String chrom, Boolean within, boolean requireSamples,
                      double minimum, Path filtered) throws IOException {
        long rows=0,eligible=0,retained=0;
        try (var lines=reader(file);
             var out=filtered==null ? null : new BufferedWriter(new OutputStreamWriter(
                     new GZIPOutputStream(Files.newOutputStream(filtered,StandardOpenOption.CREATE_NEW)),StandardCharsets.UTF_8))) {
            String line;
            while ((line=lines.readLine())!=null) {
                String[] f=line.strip().split("\\s+");
                if (f.length!=8) throw new IOException("Expected eight columns in the hap-ibd segment input");
                validatePair(f);
                if (within!=null && within!=f[0].equals(f[2])) throw new IOException("Unexpected IBD/HBD sample pairing");
                rows++;
                boolean present=cohort==null || cohort.samples().contains(f[0]) && cohort.samples().contains(f[2]);
                if (!present && requireSamples) throw new IOException("Output has an unknown or excluded sample");
                if (present && (chrom==null || chrom.equals(f[4]))) {
                    eligible++;
                    if (Double.parseDouble(f[7])>=minimum) {
                        retained++;
                        if (out!=null) {out.write(line);out.write('\n');}
                    }
                }
            }
        }
        return new Count(rows,eligible,retained);
    }

    static long endpoints(Path file,Cohort cohort,String chrom,int quantiles,int samples) throws IOException {
        try (var lines=reader(file)) {
            String header=lines.readLine();
            if (header==null || !header.startsWith("ID1\tHAP1\tID2\tHAP2\tCHROM\tSTART\tEND\tCM\tFOCUS\t"))
                throw new IOException("Unexpected ibd-ends output header");
            String[] fields=header.split("\t",-1);
            if (fields.length!=9+3L*(quantiles+samples)) throw new IOException("Wrong number of endpoint columns");
            long n=0;
            String line;
            while ((line=lines.readLine())!=null) {
                var f=line.split("\t",-1);
                if (f.length!=fields.length) throw new IOException("Incomplete endpoint record");
                validatePair(f);
                if (!cohort.samples().contains(f[0]) || !cohort.samples().contains(f[2]) || !chrom.equals(f[4]))
                    throw new IOException("Unexpected endpoint sample or chromosome");
                int focus=Integer.parseInt(f[8]);
                for (int i=9;i<f.length;i+=3)
                    if (Integer.parseInt(f[i])>focus || Integer.parseInt(f[i+1])<focus || !nonnegative(f[i+2]))
                        throw new IOException("Invalid endpoint interval around the focal position");
                n++;
            }
            return n;
        }
    }
}
