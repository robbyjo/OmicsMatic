/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedReader;
import java.io.IOException;
import java.math.BigDecimal;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.regex.Pattern;

import static org.jlinalg.cli.FollowupSupport.textReader;

/** Autosomal, diploid, biallelic subset of PLINK 2 VCF dosage import. */
final class PlinkDsVcf {
    private PlinkDsVcf() {}

    interface Sink {
        void variant(String chromosome, String pos, String id, String ref, String alt, String r2,
                     double[] dosage) throws IOException;
    }

    private static final String HEADER = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t";
    private static final Pattern AUTOSOME = Pattern.compile("(?:chr)?([1-9]|1[0-9]|2[0-2])");
    private static final Pattern ALLELE = Pattern.compile("[ACGTN]+");
    private static final Pattern DECIMAL = Pattern.compile("[+-]?(?:[0-9]+(?:\\.[0-9]*)?|\\.[0-9]+)(?:[eE][+-]?[0-9]+)?");
    private static final int SCALE = 16384;

    /** PLINK's default single-part sample ID maps to FID 0 and the entire VCF column name as IID. */
    static List<String> samples(Path vcf, String field) throws IOException {
        try (var in = textReader(vcf)) {
            return header(in, field);
        }
    }

    private static List<String> header(BufferedReader in, String field) throws IOException {
        if (!"DS".equals(field) && !"GP".equals(field)) throw new IOException("Choose --dosage DS or GP");
        String line = in.readLine();
        if (line == null || !line.matches("##fileformat=VCFv4\\.[0-9]+"))
            throw new IOException("Expected a VCFv4 fileformat header");
        boolean declared = false;
        while ((line = in.readLine()) != null && line.startsWith("##")) {
            if (line.startsWith("##FORMAT=<ID=" + field + ",")) {
                if (declared) throw new IOException("Repeated FORMAT/" + field + " declaration");
                declared = true;
            }
        }
        if (!declared) throw new IOException("VCF must declare FORMAT/" + field);
        if (line == null || !line.startsWith(HEADER))
            throw new IOException("Expected tab-separated VCF #CHROM through FORMAT header and sample IDs");
        String[] ids = line.substring(HEADER.length()).split("\t", -1);
        if (ids.length < 2) throw new IOException("Expected at least two VCF samples");
        var seen = new HashSet<String>();
        for (String iid : ids) {
            if (!identifier(iid) || iid.equals("0")) throw new IOException("Invalid VCF sample IID. Check sample names");
            if (!seen.add(iid)) throw new IOException("Duplicate VCF sample IID. Supply unique sample names");
        }
        return List.of(ids);
    }

    private static boolean identifier(String id) {
        return !id.isEmpty() && !id.equals(".") && !id.startsWith("#") && id.indexOf('\ufffd') < 0
                && id.codePoints().noneMatch(c -> Character.isWhitespace(c) || Character.isSpaceChar(c)
                        || Character.isISOControl(c));
    }

    static void scan(Path vcf, String field, List<String> samples, boolean p107, Sink sink,
                     Map<String,Object> manifest, List<String> warnings) throws IOException {
        scan(vcf, field, samples, p107, sink, manifest, warnings, false);
    }

    static void scan(Path vcf, String field, List<String> samples, boolean p107, Sink sink,
                     Map<String,Object> manifest, List<String> warnings, boolean requireUnphased) throws IOException {
        var ids = new HashSet<String>();
        long present = 0, fallback = 0, missing = 0, skipped = 0, record = 0;
        boolean gp = field.equals("GP");
        try (var in = textReader(vcf)) {
            if (!header(in, field).equals(samples)) throw new IOException("VCF sample IDs or order changed since reading the header");
            String line;
            while ((line = in.readLine()) != null) {
                record++;
                String[] row = line.split("\t", -1);
                if (row.length != 9 + samples.size())
                    throw new IOException("Unexpected VCF column count at data row " + record);
                if (!identifier(row[0])) throw new IOException("Invalid VCF chromosome at data row " + record);
                var chr = AUTOSOME.matcher(row[0]);
                if (!chr.matches()) {
                    skipped++;
                    continue;
                }
                String id = row[2];
                if (!identifier(id) || id.contains(";") || id.contains(","))
                    throw new IOException("Expected a single named VCF marker at data row " + record);
                if (!ids.add(id)) throw new IOException("Duplicate VCF marker ID " + id);
                try {
                    if (!row[1].matches("[0-9]+") || Integer.parseInt(row[1]) < 1) throw new NumberFormatException();
                } catch (NumberFormatException ex) {
                    throw new IOException("Expected a positive integer VCF position at " + id);
                }
                if (!ALLELE.matcher(row[3]).matches() || !ALLELE.matcher(row[4]).matches() || row[3].equals(row[4]))
                    throw new IOException("Expected distinct biallelic VCF REF and ALT sequences (ACGTN) at " + id);
                String quality = r2(row[7], id, p107);
                var format = Arrays.asList(row[8].split(":", -1));
                if (format.contains("") || new HashSet<>(format).size() != format.size() || format.indexOf("GT") > 0)
                    throw new IOException("Check VCF FORMAT keys at " + id + ". Require unique keys with GT first when present");
                int index = format.indexOf(field);
                if (index < 0) throw new IOException("Missing FORMAT/" + field + " at " + id);
                if (requireUnphased && (format.contains("HDS") || format.contains("AP1") || format.contains("AP2")))
                    throw new IOException("Phased dosage fields at " + id
                            + ". Use --engine plink2 with a phase-aware panel or provide unphased dosages");
                boolean hasGt = format.get(0).equals("GT");
                double[] dosage = new double[samples.size()];
                for (int i = 0; i < dosage.length; i++) {
                    try {
                        String[] cell = row[9 + i].split(":", -1);
                        if (cell.length > format.size() || Arrays.asList(cell).contains(""))
                            throw new IOException("Check empty or extra VCF sample fields");
                        if (requireUnphased && hasGt && cell[0].contains("|"))
                            throw new IOException("Phased GT detected. Use --engine plink2 to preserve phase");
                        double gt = hasGt ? genotype(cell[0]) : Double.NaN;
                        String value = index < cell.length ? cell[index] : ".";
                        if (value.equals(".") || (gp && value.equals(".,.,."))) {
                            dosage[i] = gt;
                            if (Double.isNaN(gt)) missing++;
                            else fallback++;
                        } else {
                            double d = gp ? expectation(value) : number(value, "DS", 2);
                            // PLINK treats an explicit zero-mass triple as missing even when GT is called.
                            if (Double.isNaN(d)) {
                                dosage[i] = Double.NaN;
                                missing++;
                                continue;
                            }
                            // PGEN stores biallelic ALT dosage in integer multiples of 2^-14.
                            dosage[i] = Math.floor(d * SCALE + 0.5) / SCALE;
                            present++;
                        }
                    } catch (IOException ex) {
                        throw new IOException(ex.getMessage() + " at " + id + ", sample column " + (10 + i), ex);
                    }
                }
                sink.variant(chr.group(1), row[1], id, row[3], row[4], quality, dosage);
            }
        }
        if (present == 0) throw new IOException("No autosomal FORMAT/" + field + " values found. Check the selected dosage field");
        manifest.put("vcf_dosage_present", present);
        manifest.put("vcf_dosage_missing", fallback + missing);
        manifest.put("vcf_gt_fallback", fallback);
        manifest.put("vcf_genotype_missing", missing);
        manifest.put("vcf_non_autosomal_skipped", skipped);
        manifest.put("vcf_dosage_scale", SCALE);
        if (fallback + missing > 0)
            warnings.add("WARNING. " + (fallback + missing) + " VCF " + field + " values missing. Used GT for "
                    + fallback + " and left " + missing + " missing. Check genotype coverage before interpreting results.");
        if (skipped > 0)
            warnings.add("WARNING. Skipped " + skipped + " VCF records outside chromosomes 1-22. Check chromosome labels.");
    }

    private static double genotype(String value) throws IOException {
        return switch (value) {
            case ".", "./.", ".|." -> Double.NaN;
            case "0/0", "0|0" -> 0;
            case "0/1", "1/0", "0|1", "1|0" -> 1;
            case "1/1", "1|1" -> 2;
            default -> throw new IOException("Expected diploid biallelic GT or a complete missing call");
        };
    }

    // GP-force selects GP even if DS is present. Normalize probabilities rounded by the VCF writer.
    private static double expectation(String value) throws IOException {
        String[] p = value.split(",", -1);
        if (p.length != 3) throw new IOException("Expected three diploid GP probabilities");
        double p0 = number(p[0], "GP", 1), p1 = number(p[1], "GP", 1), p2 = number(p[2], "GP", 1);
        double sum = p0 + p1 + p2;
        if (sum == 0) return Double.NaN;
        return (p1 + 2 * p2) / sum;
    }

    private static String r2(String info, String id, boolean p107) throws IOException {
        String value = null;
        for (String item : info.split(";", -1)) {
            if (item.equals("R2")) throw new IOException("Missing INFO/R2 value at " + id);
            if (item.startsWith("R2=")) {
                if (value != null) throw new IOException("Repeated INFO/R2 at " + id);
                value = item.substring(3);
            }
        }
        if (value == null || value.equals(".")) {
            if (p107) throw new IOException("P107 requires a numeric INFO/R2 at " + id + ". Verify the imputation field");
            return ".";
        }
        number(value, "INFO/R2 at " + id, 1);
        return value;
    }

    private static double number(String token, String field, int max) throws IOException {
        if (DECIMAL.matcher(token).matches()) {
            try {
                var x = new BigDecimal(token);
                if (x.signum() >= 0 && x.compareTo(BigDecimal.valueOf(max)) <= 0) {
                    double d = x.doubleValue();
                    if (d != 0 || x.signum() == 0) return d;
                }
            } catch (NumberFormatException ignored) {
                // Reject values outside the decimal parser's exponent range with the field diagnostic.
            }
        }
        throw new IOException("Expected a finite " + field + " decimal between 0 and " + max);
    }
}
