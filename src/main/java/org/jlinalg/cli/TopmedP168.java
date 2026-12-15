/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.regex.Pattern;

/** P168 dosage windows and sample missingness after site QC. */
final class TopmedP168 {
    private TopmedP168() {}
    private static final Pattern AUTOSOME = Pattern.compile("(?:chr)?(?:[1-9]|1[0-9]|2[0-2])");

    private static String call(String sample, int index) throws IOException {
        if (sample.equals(".")) return "./.";
        int start = 0;
        for (int j = 0; j < index; j++) {
            start = sample.indexOf(':', start) + 1;
            if (start == 0) return "./."; // VCF allows omitted trailing fields
        }
        int end = sample.indexOf(':', start);
        String ds = end == -1 ? sample.substring(start) : sample.substring(start,end);
        if (ds.equals(".")) return "./.";
        double value = Double.parseDouble(ds);
        if (!Double.isFinite(value) || value < 0 || value > 2)
            throw new IOException("Expected a diploid alternate-allele DS in [0,2] or '.'");
        if (value <= 0.1) return "0/0";
        if (value >= 0.9 && value <= 1.1) return "0/1";
        if (value >= 1.9) return "1/1";
        return "./.";
    }

    private static String[] header(BufferedReader reader, BufferedWriter out) throws IOException {
        String h = reader.readLine();
        if (h == null || !h.startsWith("##fileformat=VCFv4."))
            throw new IOException("Expected an autosomal VCF 4 file with FORMAT/DS");
        do {
            if (out != null && (h.startsWith("##fileformat=") || h.startsWith("##contig=")
                    || h.startsWith("##FILTER=") || h.startsWith("##reference=")
                    || h.startsWith("##ALT="))) out.write(h + "\n");
            h = reader.readLine();
        } while (h != null && h.startsWith("##"));
        if (h == null || !h.startsWith("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"))
            throw new IOException("Missing VCF sample header");
        String[] columns = h.split("\t",-1);
        Set<String> seen = new HashSet<>();
        for (int i = 9; i < columns.length; i++)
            if (columns[i].isBlank() || !seen.add(columns[i])) throw new IOException("Missing or duplicate sample");
        return columns;
    }

    private static long scan(BufferedReader in, long[] missing, boolean[] keep, BufferedWriter out)
            throws IOException {
        long n = 0;
        for (String line; (line = in.readLine()) != null;) {
            ++n;
            String[] v = line.split("\t",-1);
            if (v.length != missing.length || !AUTOSOME.matcher(v[0]).matches()
                    || v[4].isBlank() || v[4].equals(".") || v[4].contains(","))
                throw new IOException("Provide site-filtered biallelic autosomes. Check record " + n);
            var format = Arrays.asList(v[8].split(":",-1));
            int index = format.indexOf("DS");
            if (index < 0 || index != format.lastIndexOf("DS"))
                throw new IOException("Expected one FORMAT/DS field at record " + n);
            if (out != null) {
                for (int i = 0; i < 7; i++) out.write(v[i] + "\t");
                out.write(".\tGT");
            }
            for (int i = 9; i < v.length; ++i) {
                if (out != null && !keep[i]) continue;
                String gt = call(v[i],index);
                if (out != null) out.write("\t" + gt);
                else if (gt.equals("./.")) missing[i]++;
            }
            if (out != null) out.write('\n');
        }
        return n;
    }

    static void run(Map<String,String> opts, Path dir, Map<String,Object> manifest,
            List<String> warnings) throws Exception {
        var file = AnalysisFileSupport.input(opts,"vcf");
        String[] header;
        long[] missing;
        long n;
        try (var in = FollowupSupport.textReader(file.path())) {
            header = header(in,null);
            missing = new long[header.length];
            n = scan(in, missing, null, null);
        }
        file.check();
        if (n == 0) throw new IOException("No variants for sample missingness");
        boolean[] keep = new boolean[header.length];
        int retained = 0;
        try (var t = VariantScoreAnalysis.output(dir,"samples.tsv","sample","variants","called","missing","retained")) {
            for (int i = 9; i < header.length; ++i) {
                keep[i] = missing[i] <= n / 10;
                if (keep[i]) ++retained;
                t.printRecord(header[i], n, n - missing[i], missing[i], keep[i]);
            }
        }
        manifest.put("vcf_sha256",file.sha256());
        manifest.put("retained_samples",retained);
        manifest.put("variants",n);
        if (retained == 0) {
            warnings.add("No samples passed. See samples.tsv and check prior site QC and DS units. No hardcalls.vcf written.");
            return;
        }
        try (var in = FollowupSupport.textReader(file.path());
                var out = Files.newBufferedWriter(dir.resolve("hardcalls.vcf"))) {
            if (!Arrays.equals(header,header(in,out))) throw new IOException("Input header changed");
            out.write("##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Unphased P168 dosage call\">\n");
            out.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT");
            for (int i = 9; i < header.length; i++) if (keep[i]) out.write("\t" + header[i]);
            out.write('\n');
            if (scan(in, missing, keep, out) != n) throw new IOException("Input record count changed");
        }
        file.check();
    }
}
