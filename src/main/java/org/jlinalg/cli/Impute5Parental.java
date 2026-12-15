/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.util.BlockCompressedOutputStream;
import java.io.BufferedReader;
import java.io.BufferedWriter;
import java.io.IOException;
import java.io.OutputStreamWriter;
import java.io.PrintStream;
import java.math.BigDecimal;
import java.nio.charset.StandardCharsets;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.HashMap;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;

/** Re-encode ordered maternal and paternal haplotype probabilities using the R036 equations. */
final class Impute5Parental {
    private Impute5Parental() { }

    static final String HELP = """
            impute5 parental-dosage --vcf phased.vcf.gz --assignments probabilities.tsv --out NEW
              [--filter paper|tutorial|prefiltered]  (default: paper)
              Read phased biallelic GT and paired FORMAT/AP with the maternal prediction first.
              Supply sample and assignment_probability columns, or the upstream target-first table.
              Outputs BGZF maternal, paternal and heterozygote differential GT:DS:GP VCFs.
            """;
    private static final List<String> FIXED = List.of("#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT");
    private static final BigDecimal INFO_LIMIT = new BigDecimal("0.8");
    private static final BigDecimal MAF_LIMIT = new BigDecimal("0.01");
    private static final String FORMATS = """
            ##FORMAT=<ID=GT,Number=1,Type=String,Description="Study-specific encoded genotype">
            ##FORMAT=<ID=DS,Number=1,Type=Float,Description="Study-specific encoded dosage">
            ##FORMAT=<ID=GP,Number=G,Type=Float,Description="Study-specific encoded genotype probabilities">
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (Arrays.asList(args).contains("--help")) { out.print(HELP); return 0; }
        try {
            var options = FollowupSupport.options(args, Set.of("vcf", "assignments", "filter", "out"));
            return VariantScoreAnalysis.execute("IMPUTE5", "parental-dosage", options, out, err,
                    (directory, manifest, warnings) -> encode(options, directory, manifest, warnings));
        } catch (Exception ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See impute5 parental-dosage --help.");
            return 2;
        }
    }

    private enum Filter { PAPER, TUTORIAL, PREFILTERED }

    private static void encode(Map<String,String> options, Path dir, Map<String,Object> manifest,
                               List<String> warnings) throws IOException {
        String mode = options.getOrDefault("filter", "paper");
        Filter filter = switch (mode) {
            case "paper" -> Filter.PAPER;
            case "tutorial" -> Filter.TUTORIAL;
            case "prefiltered" -> Filter.PREFILTERED;
            default -> throw new IOException("Select --filter paper, tutorial or prefiltered");
        };
        Path vcf = Path.of(FollowupSupport.required(options, "vcf"));
        Path assignments = Path.of(FollowupSupport.required(options, "assignments"));
        var probabilities = readAssignments(assignments);
        long read = 0, kept = 0, homozygotes = 0, excludedInfo = 0, excludedMaf = 0, retainedMissingInfo = 0;
        try (var in = FollowupSupport.textReader(vcf);
             var maternal = writer(dir.resolve("maternal.vcf.gz"));
             var paternal = writer(dir.resolve("paternal.vcf.gz"));
             var differential = writer(dir.resolve("differential.vcf.gz"))) {
            var outputs = List.of(maternal, paternal, differential);
            var samples = header(in, outputs);
            double[] probabilitiesBySample = new double[samples.size()];
            int absent = 0;
            for (int i = 0; i < samples.size(); i++) {
                Double p = probabilities.get(samples.get(i));
                if (p == null) absent++;
                probabilitiesBySample[i] = p == null ? 0.5 : p;
            }
            if (absent > 0) warnings.add(absent + " VCF samples lack an assignment. Applied the authors' default probability of 0.5.");
            manifest.put("samples", samples.size());
            manifest.put("defaulted_assignments", absent);
            manifest.put("unused_assignments", probabilities.size() - (samples.size() - absent));
            String line;
            while ((line = in.readLine()) != null) {
                read++;
                String[] fields = line.split("\t", -1);
                if (fields.length != samples.size() + 9 || fields[0].isBlank())
                    throw new IOException("Invalid VCF columns on variant row " + read);
                String locus = fields[0] + ":" + fields[1];
                if (fields[3].isEmpty() || fields[4].isEmpty() || fields[4].contains(",") || fields[4].equals(".")
                        || fields[3].equals(".") || fields[3].equals(fields[4]))
                    throw new IOException("Require one distinct REF and ALT at " + locus);
                if (Integer.parseInt(fields[1]) < 1) throw new IOException("Invalid position at " + locus);
                List<String> fmt = TopmedImputationAudit.format(fields[8], locus);
                int ap = fmt.indexOf("AP");
                if (!fmt.get(0).equals("GT") || ap < 0) throw new IOException("Require phased GT and paired FORMAT/AP at " + locus);
                var reason = exclusion(fields, fmt, filter, locus);
                if (reason == Exclusion.INFO) { excludedInfo++; continue; }
                if (reason == Exclusion.MAF) { excludedMaf++; continue; }
                if (reason == Exclusion.RETAIN_MISSING_INFO) retainedMissingInfo++;
                String prefix = String.join("\t", Arrays.copyOf(fields, 8)) + "\tGT:DS:GP";
                for (var output : outputs) output.write(prefix);
                for (int i = 0; i < samples.size(); i++) {
                    String[] values = TopmedImputationAudit.values(fields[i + 9], fmt, locus);
                    String gt = values[0];
                    if (!(gt.equals("0|0") || gt.equals("0|1") || gt.equals("1|0") || gt.equals("1|1")))
                        throw new IOException("Require a fully called, phased biallelic GT at " + locus + " for " + samples.get(i));
                    String[] pair = TopmedImputationAudit.field(values, ap).split(",", -1);
                    if (pair.length != 2) throw new IOException("FORMAT/AP must contain two ordered values at " + locus);
                    double left = probability(pair[0], "left AP at " + locus);
                    double right = probability(pair[1], "right AP at " + locus);
                    double p = probabilitiesBySample[i];
                    double mat = left * p + right * (1 - p);
                    double pat = left * (1 - p) + right * p;
                    maternal.write(haplotype(mat));
                    paternal.write(haplotype(pat));
                    if (gt.charAt(0) == gt.charAt(2)) {
                        differential.write("\t./.:.:0,0,0");
                        homozygotes++;
                    } else {
                        double sum = mat + pat;
                        if (sum == 0) throw new IOException("Differential probabilities are undefined for a heterozygous GT with zero total AP at " + locus + " for " + samples.get(i));
                        double patFraction = pat / sum;
                        differential.write("\t" + (mat > pat ? "0|0" : "1|1") + ":" + patFraction
                                + ":" + (mat / sum) + "," + patFraction + ",0");
                    }
                }
                for (var output : outputs) output.write('\n');
                kept++;
            }
        }
        manifest.put("filter", mode);
        manifest.put("input_variants", read);
        manifest.put("retained_missing_info", retainedMissingInfo);
        if (retainedMissingInfo > 0) warnings.add(retainedMissingInfo + " retained sites have missing INFO. The tutorial excludes only defined scores below its cutoff.");
        manifest.put("written_variants", kept);
        manifest.put("excluded_info", excludedInfo);
        manifest.put("excluded_maf_after_info", excludedMaf);
        manifest.put("differential_missing_homozygotes", homozygotes);
        manifest.put("input_vcf_sha256", FollowupSupport.hash(vcf));
        manifest.put("assignments_sha256", FollowupSupport.hash(assignments));
        if (kept == 0) warnings.add("No variants were written. Check the input sites and selected filter.");
    }
    private static String haplotype(double d) {
        // Python round(0.5) is zero in the released encoder.
        return "\t" + (d > 0.5 ? "1|0" : "0|0") + ":" + d + ":" + (1 - d) + "," + d + ",0";
    }

    private static double probability(String value, String field) throws IOException {
        double p;
        try { p = Double.parseDouble(value); }
        catch (NumberFormatException ex) { throw new IOException("Expected a numeric probability for " + field); }
        if (!Double.isFinite(p) || p < 0 || p > 1) throw new IOException("Probability outside [0,1] for " + field);
        return p;
    }

    private static Map<String,Double> readAssignments(Path path) throws IOException {
        Map<String,Double> map = new HashMap<>();
        try (var reader = FollowupSupport.textReader(path)) {
            String first = reader.readLine();
            if (first == null) throw new IOException("Missing assignments header");
            List<String> header = Arrays.asList(first.strip().split("\\s+"));
            int name = header.indexOf("sample");
            int value = header.indexOf("assignment_probability");
            if (header.get(0).equals("target") && header.size() >= 5) { name = 0; value = 4; }
            if (name < 0 || value < 0 || new HashSet<>(header).size() != header.size())
                throw new IOException("Expected sample and assignment_probability, or the authors' target-first header");
            String row;
            while ((row = reader.readLine()) != null) {
                String[] fields = row.strip().split("\\s+");
                if (fields.length != header.size() || fields[name].isBlank())
                    throw new IOException("Invalid field count or sample in assignment table");
                if (map.putIfAbsent(fields[name], probability(fields[value], "assignment for " + fields[name])) != null)
                    throw new IOException("Duplicate assignment for " + fields[name]);
            }
        }
        return map;
    }

    private static BufferedWriter writer(Path path) throws IOException {
        return new BufferedWriter(new OutputStreamWriter(new BlockCompressedOutputStream(path.toFile()), StandardCharsets.UTF_8));
    }

    private static List<String> header(BufferedReader in, List<BufferedWriter> outputs) throws IOException {
        String line = in.readLine();
        if (line == null || !line.startsWith("##fileformat=VCFv4.")) throw new IOException("Require a VCF 4.x header");
        while (line != null && line.startsWith("##")) {
            if (!line.startsWith("##FORMAT=")) for (var output : outputs) { output.write(line); output.write('\n'); }
            line = in.readLine();
        }
        if (line == null) throw new IOException("Missing #CHROM header");
        var columns = Arrays.asList(line.split("\t", -1));
        if (columns.size() <= 9 || !columns.subList(0, 9).equals(FIXED))
            throw new IOException("Expected the nine fixed VCF columns and samples");
        var samples = columns.subList(9, columns.size());
        if (samples.stream().anyMatch(String::isBlank) || new HashSet<>(samples).size() != samples.size())
            throw new IOException("Require distinct nonblank VCF sample IDs");
        for (var output : outputs) {
            output.write(FORMATS);
            output.write("##OmicsMaticSiteAnnotations=Input-site annotations retained before parental encoding\n");
            output.write(line); output.write('\n');
        }
        return samples;
    }

    private enum Exclusion { NONE, INFO, MAF, RETAIN_MISSING_INFO }
    private static Exclusion exclusion(String[] row, List<String> format, Filter filter, String locus) throws IOException {
        if (filter == Filter.PREFILTERED) return Exclusion.NONE;
        Map<String,String> annotations = new HashMap<>();
        for (String item : row[7].split(";", -1)) {
            int sep = item.indexOf('=');
            if (sep > 0 && annotations.putIfAbsent(item.substring(0,sep), item.substring(sep+1)) != null)
                throw new IOException("Duplicate INFO tag at " + locus);
        }
        String score = annotations.get("INFO");
        boolean missingInfo = !available(score);
        if (filter == Filter.PAPER) {
            if (decimal(score, "INFO/INFO", locus).compareTo(INFO_LIMIT) <= 0) return Exclusion.INFO;
        } else if (!missingInfo) {
            // HTSlib stores VCF Float values at single precision before bcftools compares the score.
            float value = decimal(score, "INFO/INFO", locus).floatValue();
            if (!Float.isFinite(value)) throw new IOException("INFO/INFO is outside the VCF Float range at " + locus);
            if (value < 0.8f) return Exclusion.INFO;
        }
        int mafComparison;
        if (filter == Filter.PAPER && (available(annotations.get("MAF")) || available(annotations.get("AF")))) {
            boolean isMaf = available(annotations.get("MAF"));
            BigDecimal value = decimal(annotations.get(isMaf ? "MAF" : "AF"), isMaf ? "INFO/MAF" : "INFO/AF", locus);
            BigDecimal max = isMaf ? new BigDecimal("0.5") : BigDecimal.ONE;
            if (value.signum() < 0 || value.compareTo(max) > 0) throw new IOException("Frequency outside its range at " + locus);
            mafComparison = value.min(BigDecimal.ONE.subtract(value)).compareTo(MAF_LIMIT);
        } else {
            long ac = 0, an = 0;
            if (available(annotations.get("AC")) && available(annotations.get("AN"))) {
                ac = Long.parseLong(annotations.get("AC"));
                an = Long.parseLong(annotations.get("AN"));
            } else {
                for (int i = 9; i < row.length; i++) {
                    String gt = TopmedImputationAudit.values(row[i], format, locus)[0];
                    if (!(gt.length() == 1 || (gt.length() == 3 && (gt.charAt(1) == '|' || gt.charAt(1) == '/'))))
                        throw new IOException("Invalid biallelic GT for allele counts at " + locus);
                    for (int j = 0; j < gt.length(); j += 2) {
                        char allele = gt.charAt(j);
                        if (allele == '.') continue;
                        if (allele != '0' && allele != '1') throw new IOException("Non-biallelic GT at " + locus);
                        an++;
                        if (allele == '1') ac++;
                    }
                }
            }
            if (an == 0 && ac == 0 && filter == Filter.TUTORIAL) return Exclusion.MAF;
            if (an <= 0 || ac < 0 || ac > an) throw new IOException("Unusable AC/AN counts at " + locus);
            mafComparison = BigDecimal.valueOf(Math.min(ac, an-ac)).compareTo(MAF_LIMIT.multiply(BigDecimal.valueOf(an)));
        }
        if (mafComparison < 0 || (mafComparison == 0 && filter == Filter.PAPER)) return Exclusion.MAF;
        return missingInfo ? Exclusion.RETAIN_MISSING_INFO : Exclusion.NONE;
    }

    private static boolean available(String value) { return value != null && !value.equals("."); }

    private static BigDecimal decimal(String text, String name, String locus) throws IOException {
        if (!available(text)) throw new IOException("Missing " + name + " at " + locus);
        try { return new BigDecimal(text); }
        catch (NumberFormatException ex) { throw new IOException("Invalid " + name + " at " + locus); }
    }
}
