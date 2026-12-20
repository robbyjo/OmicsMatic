/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.math.BigDecimal;
import java.math.RoundingMode;
import java.nio.file.*;
import java.util.*;
import java.util.regex.Pattern;

/** One filtered sample or matched pair. No inference from genotypes or downstream curation. */
final class ExomeBurden {
    private ExomeBurden() {}
    private static final String HEADER = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO";
    private static final Pattern DNA = Pattern.compile("[ACGTNacgtn]+");
    private static final Pattern LABEL = Pattern.compile("[^\\s;,|=]+");
    private static final Pattern POS = Pattern.compile("[1-9][0-9]*");

    static long calculate(Path path, long bases, ExomeTargets targets, String unit, Path dir,
                          List<String> warnings) throws IOException {
        boolean alleles = "allele".equals(unit);
        if (!alleles && !"record".equals(unit))
            throw new IOException("Choose --unit record or --unit allele. R006 does not specify multiallelic counting");
        if (bases <= 0) throw new IOException("Supply the positive captured and sequenced size in bases");
        var contigs = new HashSet<String>();
        var atPosition = new HashSet<String>();
        String chrom = null;
        long previous = 0, records = 0, passed = 0, passingAlts = 0, offTarget = 0, ambiguous = 0, multi = 0;
        try (var in = ExomeTargets.reader(path);
             var out = Files.newBufferedWriter(dir.resolve("records.tsv"))) {
            out.write("chrom\tpos\tref\talt\tfilter\tas_filter_status\tpass_records\tpass_alleles\tcounted\n");
            String text = in.readLine();
            if (text == null || !text.matches("##fileformat=VCFv4\\.[0-9]+"))
                throw new IOException("Expected a VCF 4.x file with a fileformat header");
            long line = 1;
            do {
                text = in.readLine();
                line++;
            } while (text != null && text.startsWith("##"));
            if (text == null || !(text.equals(HEADER) || text.startsWith(HEADER + "\tFORMAT\t")))
                throw new IOException("Expected the eight VCF columns, optionally followed by FORMAT and samples");
            String[] columns = text.split("\t", -1);
            var samples = new HashSet<String>();
            for (int i = 9; i < columns.length; i++) {
                if (columns[i].isBlank() || !samples.add(columns[i]))
                    throw new IOException("Expected unique nonempty sample names");
            }
            while ((text = in.readLine()) != null) {
                line++;
                String[] v = text.split("\t", -1);
                if (v.length != columns.length || Arrays.stream(v).anyMatch(String::isEmpty))
                    throw invalid(line, "check column count and empty fields");
                if (v[0].startsWith("#") || v[0].equals(".") || v[0].chars().anyMatch(Character::isWhitespace))
                    throw invalid(line, "check chromosome");
                if (!POS.matcher(v[1]).matches()) throw invalid(line, "expected a positive VCF position");
                long pos;
                try { pos = Long.parseLong(v[1]); }
                catch (NumberFormatException e) { throw invalid(line, "VCF position overflow"); }
                if (!v[0].equals(chrom)) {
                    if (!contigs.add(v[0])) throw invalid(line, "group rows by chromosome");
                    chrom = v[0];
                    previous = 0;
                }
                if (pos < previous) throw invalid(line, "sort VCF positions within each chromosome");
                if (pos != previous) atPosition.clear();
                previous = pos;
                String[] alts = v[4].split(",", -1);
                if (!DNA.matcher(v[3]).matches()) throw invalid(line, "expected a DNA REF");
                for (String alt : alts) {
                    if (!DNA.matcher(alt).matches() || alt.equalsIgnoreCase(v[3]))
                        throw invalid(line, "expected distinct small-variant DNA ALTs without symbolic alleles");
                    if (!atPosition.add((v[3] + ">" + alt).toUpperCase(Locale.ROOT)))
                        throw invalid(line, "duplicate allele at this position");
                }
                boolean pass = v[6].equals("PASS");
                if (!pass) {
                    for (String f : v[6].split(";", -1))
                        if (f.equals(".") || f.equals("0") || f.equals("PASS") || !LABEL.matcher(f).matches())
                            throw invalid(line, "supply a filtered VCF with PASS or explicit filter labels");
                }
                String as = null;
                for (String info : v[7].split(";", -1)) {
                    if (info.equals("AS_FilterStatus")) throw invalid(line, "missing AS_FilterStatus value");
                    if (info.startsWith("AS_FilterStatus=")) {
                        if (as != null) throw invalid(line, "duplicate AS_FilterStatus");
                        as = info.substring("AS_FilterStatus=".length());
                    }
                }
                int n = countAlts(pass, alts.length, as, line);
                records++;
                if (pass) {
                    passed++;
                    if (targets != null && !targets.contains(chrom, pos)) offTarget++;
                    if (alts.length > 1) multi++;
                    if (n < 0) {
                        if (alleles) throw invalid(line, "a multiallelic PASS record needs per-ALT AS_FilterStatus"
                                + " for allele counting. Supply that evidence or explicitly choose record counting");
                        ambiguous++;
                    } else passingAlts = Math.addExact(passingAlts, n);
                }
                out.write(String.join("\t", chrom, v[1], v[3], v[4], v[6], as == null ? "-" : as,
                        pass ? "1" : "0", n < 0 ? "NA" : Integer.toString(n),
                        Integer.toString(alleles ? n : pass ? 1 : 0)));
                out.write('\n');
            }
        }
        if (records == 0) {
            warnings.add("NO_RESULT. The VCF has no records. Check upstream calling and filtering. No rate was calculated.");
            return 0;
        }
        long counted = alleles ? passingAlts : passed;
        String rate = BigDecimal.valueOf(counted).movePointRight(6)
                .divide(BigDecimal.valueOf(bases), 12, RoundingMode.HALF_UP).toPlainString();
        Files.writeString(dir.resolve("summary.tsv"),
                "unit\trecords\tpassed_records\tfiltered_records\tpassed_alleles\tcounted_variants\texome_bases\tvariants_per_mb\toff_target_pass_records\n"
                + String.join("\t", unit, "" + records, "" + passed, "" + (records - passed),
                    ambiguous == 0 ? "" + passingAlts : "NA", "" + counted, "" + bases, rate,
                    targets == null ? "NA" : "" + offTarget) + "\n");
        if (offTarget > 0) warnings.add("CHECK TARGETS. " + offTarget + " PASS record positions outside the BED."
                + " All PASS records remain eligible. Verify contig naming, assembly and call scope before use.");
        if (multi > 0) warnings.add("MULTIALLELIC. " + multi + " PASS records have multiple ALTs."
                + " The study did not specify the counting unit. Review records.tsv.");
        if (ambiguous > 0) warnings.add("UNRESOLVED. " + ambiguous + " multiallelic PASS records lack"
                + " per-allele filters. The passing allele total is NA.");
        if (passed == 0) warnings.add("No records passed. Check upstream filtering before using the zero rate.");
        return records;
    }

    // SITE means that only site-level filters apply. A failed site never contributes.
    private static int countAlts(boolean pass, int total, String as, long line) throws IOException {
        if (as == null || as.equals(".")) return !pass ? 0 : total == 1 ? 1 : -1;
        String[] fields = as.split("\\|", -1);
        if (fields.length != total) throw invalid(line, "AS_FilterStatus must have one pipe-separated entry per ALT");
        int count = 0;
        for (String f : fields) {
            if ("SITE".equals(f) || "PASS".equals(f)) count++;
            else for (String reason : f.split(",", -1))
                if (reason.equals(".") || reason.equals("SITE") || reason.equals("PASS") || !LABEL.matcher(reason).matches())
                    throw invalid(line, "invalid or ambiguous per-allele filter");
        }
        if (pass && count == 0) throw invalid(line, "PASS conflicts with AS_FilterStatus for all ALTs");
        return pass ? count : 0;
    }

    private static IOException invalid(long n, String message) {
        return new IOException("VCF line " + n + ". " + message);
    }
}
