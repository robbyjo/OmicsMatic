/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedInputStream;
import java.io.BufferedReader;
import java.io.IOException;
import java.io.InputStreamReader;
import java.math.BigDecimal;
import java.math.MathContext;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.HashMap;
import java.util.HashSet;
import java.util.Set;
import java.util.regex.Pattern;
import java.util.zip.GZIPInputStream;

/** R047 supplement, paragraph 2244. Use single-sample genotyped X calls, never reference blocks. */
final class GvcfSexCheck {
    record Result(String sample, int panelSites, int eligible, int called, int heterozygous, int absent,
                  int filtered, int missing, int haploid, int mismatched, BigDecimal expected,
                  String ratio, String callRate, String classification, String reason) {}

    private record Site(String ref, String alt, BigDecimal expectation) {}
    private static final String HEADER = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t";
    private static final BigDecimal LOW = new BigDecimal("0.2"), HIGH = new BigDecimal("0.8");
    private static final Pattern BASES = Pattern.compile("[ACGTNacgtn]+");
    private static final Pattern SYMBOL = Pattern.compile("<[A-Za-z0-9_.:+-]+>");
    private final HashMap<Integer, Site> targets = new HashMap<>();
    private int panelSites, called, heterozygous, filtered, missing, haploid, mismatched;
    private BigDecimal expected = BigDecimal.ZERO;

    private GvcfSexCheck() {}

    static Result analyze(Path panel, Path vcf, int minSites, BigDecimal minCallRate) throws IOException {
        if (minSites < 1 || minCallRate == null || minCallRate.signum() < 0 || minCallRate.compareTo(BigDecimal.ONE) > 0)
            throw new IOException("Specify a positive minimum site count and a minimum call rate in [0,1].");
        var check = new GvcfSexCheck();
        check.panel(panel);
        String sample = check.calls(vcf);
        return check.finish(sample, minSites, minCallRate);
    }

    private static BufferedReader open(Path path) throws IOException {
        var raw = new BufferedInputStream(Files.newInputStream(path), 65536);
        try {
            raw.mark(2);
            boolean gzip = raw.read() == 31 && raw.read() == 139;
            raw.reset();
            var stream = gzip ? new GZIPInputStream(raw, 65536) : raw;
            return new BufferedReader(new InputStreamReader(stream, StandardCharsets.UTF_8.newDecoder()), 65536);
        } catch (IOException e) {
            raw.close();
            throw e;
        }
    }

    private static boolean x(String chrom) {
        return chrom.equals("X") || chrom.equals("chrX");
    }

    private static int number(String value, String field, long line) throws IOException {
        try {
            for (int i = 0; i < value.length(); i++)
                if (value.charAt(i) < '0' || value.charAt(i) > '9') throw new NumberFormatException();
            int n = Integer.parseInt(value);
            if (n == 0 && field.equals("POS")) throw new NumberFormatException();
            return n;
        } catch (NumberFormatException e) {
            throw new IOException("Invalid " + field + " on line " + line + ".");
        }
    }

    private void panel(Path file) throws IOException {
        Set<Integer> seen = new HashSet<>();
        try (var input = open(file)) {
            if (!"CHROM\tPOS\tREF\tALT\tAF_NFE".equals(input.readLine()))
                throw new IOException("Use the tab-separated panel header CHROM, POS, REF, ALT, AF_NFE.");
            for (String row; (row = input.readLine()) != null;) {
                int line = ++panelSites + 1;
                String[] f = row.split("\t", -1);
                if (f.length != 5 || !x(f[0]) || f[2].length() != 1 || f[3].length() != 1
                        || !"ACGT".contains(f[2]) || !"ACGT".contains(f[3]) || f[2].equals(f[3]))
                    throw new IOException("Provide biallelic X or chrX SNPs with distinct uppercase A/C/G/T on panel line " + line + ".");
                int pos = number(f[1], "POS", line);
                if (!seen.add(pos)) throw new IOException("Duplicate X position on panel line " + line + ".");
                BigDecimal p;
                try {
                    p = new BigDecimal(f[4]);
                    if (p.signum() < 0 || p.compareTo(BigDecimal.ONE) > 0) throw new NumberFormatException();
                } catch (NumberFormatException ex) {
                    throw new IOException("Supply decimal AF_NFE in [0,1] on panel line " + line + ".");
                }
                if (p.compareTo(LOW) > 0 && p.compareTo(HIGH) < 0)
                    targets.put(pos, new Site(f[2], f[3], p.multiply(BigDecimal.ONE.subtract(p)).multiply(BigDecimal.valueOf(2))));
            }
        }
    }

    private String calls(Path file) throws IOException {
        Set<Integer> seen = new HashSet<>();
        try (var input = open(file)) {
            String row = input.readLine();
            if (row == null || !row.matches("##fileformat=VCFv4\\.[0-9]+"))
                throw new IOException("Supply a single-sample VCF 4.x after GenotypeGVCFs.");
            long line = 1;
            while ((row = input.readLine()) != null && row.startsWith("##")) {
                line++;
                if (row.startsWith("##fileformat=")) throw new IOException("Duplicate VCF version header.");
            }
            if (row == null || !row.startsWith(HEADER)) throw new IOException("Expected a single-sample VCF #CHROM header.");
            String sample = row.substring(HEADER.length());
            if (sample.isEmpty() || sample.equals(".") || sample.chars().anyMatch(c -> Character.isWhitespace(c) || Character.isISOControl(c)))
                throw new IOException("Specify exactly one named VCF sample.");
            line++;
            while ((row = input.readLine()) != null) {
                line++;
                String[] f = row.split("\t", -1);
                if (f.length != 10 || row.startsWith("#") || row.startsWith("\t") || row.endsWith("\t") || row.contains("\t\t"))
                    throw new IOException("Expected ten nonempty columns on VCF line " + line + ".");
                if (!f[8].equals("GT") && !f[8].startsWith("GT:"))
                    throw new IOException("Put GT first in FORMAT on VCF line " + line + ".");
                if (!x(f[0])) continue;
                int pos = number(f[1], "POS", line);
                if (f[4].contains("<NON_REF>") || f[4].contains("<*>"))
                    throw new IOException("Found an X gVCF allele on line " + line + ". Run GenotypeGVCFs first.");
                Site site = targets.get(pos);
                if (site == null) continue;
                if (!seen.add(pos)) throw new IOException("Duplicate target X position on VCF line " + line + ".");
                inspect(f, site, line);
            }
            return sample;
        }
    }

    private static boolean pass(String filter) {
        return filter.equals(".") || filter.equals("PASS");
    }

    private static int allele(String token, int nAlt, long line) throws IOException {
        if (token.equals(".")) return -1;
        int value = number(token, "GT allele", line);
        if (value > nAlt) throw new IOException("GT refers to a nonexistent ALT on VCF line " + line + ".");
        return value;
    }

    private void inspect(String[] f, Site site, long line) throws IOException {
        if (!BASES.matcher(f[3]).matches()) throw new IOException("Invalid REF on VCF line " + line + ".");
        boolean refOnly = f[4].equals(".");
        int nAlt = 0;
        if (!refOnly) {
            Set<String> alleles = new HashSet<>();
            alleles.add(f[3].toUpperCase(java.util.Locale.ROOT));
            for (String alt : f[4].split(",", -1)) {
                if ((!BASES.matcher(alt).matches() && !alt.equals("*") && !SYMBOL.matcher(alt).matches())
                        || !alleles.add(alt.toUpperCase(java.util.Locale.ROOT)))
                    throw new IOException("Invalid or repeated ALT on VCF line " + line + ".");
                nAlt++;
            }
        }
        String[] keys = f[8].split(":", -1), values = f[9].split(":", -1);
        if (values.length > keys.length) throw new IOException("Extra sample fields on VCF line " + line + ".");
        Set<String> names = new HashSet<>();
        boolean failed = !pass(f[6]);
        for (int i = 0; i < keys.length; i++) {
            if (keys[i].isBlank() || !names.add(keys[i]) || i < values.length && values[i].isBlank())
                throw new IOException("Invalid FORMAT or sample fields on VCF line " + line + ".");
            if (keys[i].equals("FT") && i < values.length && !pass(values[i])) failed = true;
        }
        String[] gt = values[0].split("[/|]", -1);
        if (gt.length > 2) throw new IOException("Expected haploid or diploid GT on VCF line " + line + ".");
        int a = allele(gt[0], nAlt, line), b = gt.length == 2 ? allele(gt[1], nAlt, line) : a;

        // Each eligible position contributes to exactly one category. Never impute absent positions.
        if (!site.ref().equals(f[3]) || !refOnly && !site.alt().equals(f[4])) mismatched++;
        else if (failed) filtered++;
        else if (a < 0 || b < 0) missing++;
        else if (gt.length == 1) haploid++;
        else {
            called++;
            if (a != b) heterozygous++;
            expected = expected.add(site.expectation());
        }
    }

    private static String quotient(BigDecimal numerator, BigDecimal denominator) {
        if (denominator.signum() == 0) return "NA";
        return numerator.divide(denominator, MathContext.DECIMAL128).stripTrailingZeros().toPlainString();
    }

    private Result finish(String sample, int minSites, BigDecimal minCallRate) {
        int eligible = targets.size(), absent = eligible - called - filtered - missing - haploid - mismatched;
        BigDecimal observed = BigDecimal.valueOf(heterozygous);
        BigDecimal usable = BigDecimal.valueOf(called), total = BigDecimal.valueOf(eligible);
        String classification = "NO_RESULT", reason;
        if (eligible == 0) reason = "No eligible sites. Supply X SNPs with NFE minor allele frequency above 0.2.";
        else if (called == 0) reason = "No usable diploid calls. Check genome build, REF/ALT, filters and genotypes.";
        else if (called < minSites) reason = "Too few usable sites. Supply at least " + minSites + " passing diploid calls.";
        else if (usable.compareTo(minCallRate.multiply(total)) < 0)
            reason = "Call rate below minimum. Check missing sites, allele mismatches and filters.";
        else {
            reason = "OK";
            // Compare before display rounding, including at the two exact boundaries.
            BigDecimal tenObserved = observed.multiply(BigDecimal.TEN);
            if (tenObserved.compareTo(expected.multiply(BigDecimal.valueOf(3))) < 0) classification = "MALE";
            else if (tenObserved.compareTo(expected.multiply(BigDecimal.valueOf(7))) > 0) classification = "FEMALE";
            else classification = "UNDETERMINED";
        }
        return new Result(sample, panelSites, eligible, called, heterozygous, absent, filtered, missing,
                haploid, mismatched, expected, quotient(observed, expected), quotient(usable, total), classification, reason);
    }
}
