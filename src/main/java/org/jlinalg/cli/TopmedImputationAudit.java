/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedReader;
import java.io.IOException;
import java.math.BigDecimal;
import java.math.MathContext;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.attribute.BasicFileAttributes;
import java.util.Arrays;
import java.util.HashMap;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.regex.Pattern;

/** Audits post-imputation results for one cohort on the diploid biallelic autosomal sites supplied. */
final class TopmedImputationAudit {
    static final Set<String> OPTIONS = Set.of("vcf", "maf-source", "out");
    private static final BigDecimal ONE_PERCENT = new BigDecimal("0.01");
    private static final BigDecimal POINT_EIGHT = new BigDecimal("0.8");
    private static final Pattern AUTOSOME = Pattern.compile("(?:chr)?(?:[1-9]|1[0-9]|2[0-2])");
    private static final Pattern BASES = Pattern.compile("[ACGTacgt]+");
    private static final List<String> FIXED = List.of("#CHROM","POS","ID","REF","ALT","QUAL","FILTER","INFO","FORMAT");
    private static final String NA = "NA";

    private TopmedImputationAudit() { }

    private enum Flag {
        PASS, FAIL, UNASSESSED;
        static Flag from(boolean ok) { return ok ? PASS : FAIL; }
        static Flag all(Flag... flags) {
            if (Arrays.asList(flags).contains(FAIL)) return FAIL;
            return Arrays.asList(flags).contains(UNASSESSED) ? UNASSESSED : PASS;
        }
    }

    /** Preserve printed decimal boundaries when ALT is the major allele or DS is fractional. */
    private record Frequency(BigDecimal minorCopies, BigDecimal denominator) {
        static Frequency fromAlt(BigDecimal alt, long called) {
            if (called == 0) return null;
            BigDecimal total = BigDecimal.valueOf(2L * called);
            return new Frequency(alt.min(total.subtract(alt)), total);
        }
        static Frequency fromAf(BigDecimal af) {
            return af == null ? null : new Frequency(af.min(BigDecimal.ONE.subtract(af)), BigDecimal.ONE);
        }
        Flag onePercent(boolean strict) {
            int cmp = minorCopies.compareTo(denominator.multiply(ONE_PERCENT));
            return Flag.from(strict ? cmp > 0 : cmp >= 0);
        }
        BigDecimal value() { return minorCopies.divide(denominator, MathContext.DECIMAL64); }
    }

    private static final class Sample {
        long gtCalled, dsCalled;
    }

    private static final class Site {
        final int[] gt = new int[3];
        int dsCalled;
        BigDecimal dsSum = BigDecimal.ZERO;
        int called() { return gt[0] + gt[1] + gt[2]; }
        BigDecimal altCopies() { return BigDecimal.valueOf(gt[1] + 2L * gt[2]); }
    }

    static void run(Map<String,String> options, Path out, Map<String,Object> manifest, List<String> warnings)
            throws IOException {
        Path vcf = Path.of(FollowupSupport.required(options, "vcf"));
        if (!Files.isRegularFile(vcf)) throw new VariantScoreAnalysis.Unavailable("Supply the imputed VCF: " + vcf);
        String source = options.getOrDefault("maf-source", "dosage");
        if (!Set.of("dosage", "gt", "info", "info-af").contains(source))
            throw new IOException("Choose --maf-source dosage, gt, info (INFO/MAF), or info-af (INFO/AF)");
        var initial = Files.readAttributes(vcf, BasicFileAttributes.class);
        manifest.put("vcf_sha256", FollowupSupport.hash(vcf));
        manifest.put("r022_maf_source", source);
        long eligible = 0, excluded = 0, gtSites = 0, dsSites = 0, noR2 = 0;
        try (var reader = IntogenTables.reader(vcf);
             var sites = VariantScoreAnalysis.output(out, "variants.tsv",
                 "chrom","pos","id","ref","alt","reported_r2","reported_af","reported_maf",
                 "gt_called","gt_missing","gt_missing_rate","gt_alt_af","gt_maf","hwe_p",
                 "ds_called","ds_missing","ds_missing_rate","ds_alt_sum","ds_alt_af","ds_maf",
                 "selected_maf","r022_r2_gt_0_8","r022_maf_gt_0_01","r022_site",
                 "r015_gt_maf_ge_0_01","r015_gt_missing_le_0_05","r015_hwe_ge_1e_6","r015_site_metrics");
             var omitted = VariantScoreAnalysis.output(out, "excluded.tsv","chrom","pos","id","ref","alt","reason");
             var samples = VariantScoreAnalysis.output(out, "samples.tsv","sample","eligible_sites","gt_sites",
                 "gt_called","gt_missing","gt_missing_rate","ds_sites","ds_called","ds_missing","ds_missing_rate",
                 "r015_gt_missing_le_0_02")) {
            String[] ids = header(reader);
            Sample[] perSample = new Sample[ids.length];
            Arrays.setAll(perSample, i -> new Sample());
            for (String line; (line = reader.readLine()) != null;) {
                String[] row = line.split("\t",-1);
                if (row.length != ids.length + FIXED.size())
                    throw new IOException("Wrong VCF field count at data record " + (eligible + excluded + 1));
                String locus = row[0] + ":" + row[1];
                try {
                    if (row[0].isEmpty() || Integer.parseInt(row[1]) < 1) throw new NumberFormatException();
                } catch (NumberFormatException e) {
                    throw new IOException("Invalid VCF chromosome or 1-based position at " + locus);
                }
                String reason = exclusion(row);
                if (reason != null) {
                    omitted.printRecord(row[0],row[1],row[2],row[3],row[4],reason);
                    excluded++;
                    continue;
                }
                eligible++;
                List<String> format = format(row[8], locus);
                int gt = format.indexOf("GT"), ds = format.indexOf("DS");
                if (gt >= 0) gtSites++;
                if (ds >= 0) dsSites++;
                Site site = new Site();
                for (int i = 0; i < ids.length; i++) {
                    String[] values = values(row[i+9], format, locus);
                    int copies = hardCall(field(values,gt), locus);
                    if (copies >= 0) {
                        site.gt[copies]++;
                        perSample[i].gtCalled++;
                    }
                    BigDecimal dose = number(field(values,ds), BigDecimal.valueOf(2), "FORMAT/DS", locus);
                    if (dose != null) {
                        site.dsSum = site.dsSum.add(dose);
                        site.dsCalled++;
                        perSample[i].dsCalled++;
                    }
                }
                Map<String,BigDecimal> info = info(row[7], locus);
                BigDecimal r2 = info.get("R2"), af = info.get("AF"), maf = info.get("MAF");
                if (r2 == null) noR2++;
                Frequency gtMaf = Frequency.fromAlt(site.altCopies(), site.called());
                Frequency dsMaf = Frequency.fromAlt(site.dsSum, site.dsCalled);
                Frequency selected = switch (source) {
                    case "gt" -> gtMaf;
                    case "info" -> maf == null ? null : new Frequency(maf, BigDecimal.ONE);
                    case "info-af" -> Frequency.fromAf(af);
                    default -> dsMaf;
                };
                Flag goodR2 = r2 == null ? Flag.UNASSESSED : Flag.from(r2.compareTo(POINT_EIGHT) > 0);
                Flag common = selected == null ? Flag.UNASSESSED : selected.onePercent(true);
                Flag commonGt = gtMaf == null ? Flag.UNASSESSED : gtMaf.onePercent(false);
                double hwe = org.jlinalg.genetics.HardyWeinberg.exactStrict(site.gt[0],site.gt[1],site.gt[2]);
                Flag equilibrium = Double.isNaN(hwe) ? Flag.UNASSESSED : Flag.from(hwe >= 1e-6);
                Flag missingGt = gt < 0 ? Flag.UNASSESSED : Flag.from(100L * (ids.length-site.called()) <= 5L*ids.length);
                sites.printRecord(row[0],row[1],row[2],row[3],row[4],show(r2),show(af),show(maf),
                    gt < 0 ? NA : site.called(),gt < 0 ? NA : ids.length-site.called(),
                    gt < 0 ? NA : fraction(ids.length-site.called(),ids.length),altAf(site.altCopies(),site.called()),
                    showMaf(gtMaf),Double.isNaN(hwe) ? NA : hwe,
                    ds < 0 ? NA : site.dsCalled,ds < 0 ? NA : ids.length-site.dsCalled,
                    ds < 0 ? NA : fraction(ids.length-site.dsCalled,ids.length),
                    site.dsCalled == 0 ? NA : show(site.dsSum),altAf(site.dsSum,site.dsCalled),showMaf(dsMaf),
                    showMaf(selected),goodR2,common,Flag.all(goodR2,common),commonGt,missingGt,equilibrium,
                    Flag.all(commonGt,missingGt,equilibrium));
            }
            for (int i = 0; i < ids.length; i++) {
                var s = perSample[i];
                long gtMissing = gtSites-s.gtCalled, dsMissing = dsSites-s.dsCalled;
                // A site which omits FORMAT/GT provides no evidence about this sample's hard-call missingness.
                Flag genotypeQc = eligible == 0 || gtSites != eligible ? Flag.UNASSESSED
                    : Flag.from(100L*gtMissing <= 2L*eligible);
                samples.printRecord(ids[i],eligible,gtSites,s.gtCalled,gtMissing,fraction(gtMissing,gtSites),
                    dsSites,s.dsCalled,dsMissing,fraction(dsMissing,dsSites),genotypeQc);
            }
            manifest.put("samples",ids.length);
        }
        var after = Files.readAttributes(vcf,BasicFileAttributes.class);
        if (initial.size()!=after.size() || !initial.lastModifiedTime().equals(after.lastModifiedTime())
                || !java.util.Objects.equals(initial.fileKey(),after.fileKey())) throw new IOException("Input VCF changed during audit");
        manifest.put("eligible_sites",eligible);
        manifest.put("excluded_sites",excluded);
        manifest.put("sites_with_format_gt",gtSites);
        manifest.put("sites_with_format_ds",dsSites);
        manifest.put("sites_without_reported_r2",noR2);
        warnings.add("Read each row as a separate source record within one supplied cohort. Use the population, assembly, panel and founder selection appropriate for that cohort. R022 also required matching across cohorts and GEL QC before polygenic scoring.");
        warnings.add("R015 site flags cover hard-call MAF, genotype missingness and exact HWE on supplied samples. Its additional duplicate, pedigree, relatedness and ancestry decisions require study metadata. R015's separate PGC sample analysis uses different criteria.");
        if (excluded > 0) warnings.add("Inspect excluded.tsv for "+excluded+" records outside diploid-autosomal, biallelic DNA scope.");
        if (noR2 > 0) warnings.add("Supply original INFO/R2 to assess the R022 quality threshold on "+noR2+" eligible records with missing R2. Other quality fields and empirical truth comparisons have separate meanings.");
    }

    static String[] header(BufferedReader r) throws IOException {
        String first=r.readLine();
        if (first==null || !first.startsWith("##fileformat=VCFv4."))
            throw new IOException("Expected a VCF 4.x fileformat header");
        String line;
        while ((line=r.readLine())!=null && line.startsWith("##")) { /* skip metadata */ }
        if (line==null) throw new IOException("Missing #CHROM VCF header");
        List<String> columns = Arrays.asList(line.split("\t",-1));
        if (columns.size() <= FIXED.size() || !columns.subList(0,FIXED.size()).equals(FIXED))
            throw new IOException("Expected the VCF FORMAT header followed by at least one sample");
        List<String> samples = columns.subList(FIXED.size(),columns.size());
        if (samples.stream().anyMatch(String::isBlank) || samples.size()!=new HashSet<>(samples).size())
            throw new IOException("Require nonblank, distinct VCF sample identifiers");
        return samples.toArray(String[]::new);
    }

    static String exclusion(String[] row) {
        if (!AUTOSOME.matcher(row[0]).matches()) return "NON_AUTOSOMAL_CONTIG";
        if (row[4].contains(",")) return "MULTIALLELIC";
        if (!BASES.matcher(row[3]).matches() || !BASES.matcher(row[4]).matches()) return "NON_LITERAL_DNA";
        if (row[3].equalsIgnoreCase(row[4])) return "IDENTICAL_ALLELES";
        return null;
    }

    static List<String> format(String raw, String locus) throws IOException {
        List<String> format = Arrays.asList(raw.split(":", -1));
        if (format.contains("") || new HashSet<>(format).size() != format.size()
                || (format.contains(".") && format.size() != 1))
            throw new IOException("Invalid or duplicate FORMAT field at " + locus);
        if (format.indexOf("GT") > 0)
            throw new IOException("VCF FORMAT/GT must be first when present at " + locus);
        return format;
    }

    static String[] values(String raw, List<String> format, String locus) throws IOException {
        if (raw.isEmpty() || (format.get(0).equals(".") && !raw.equals(".")))
            throw new IOException("Missing FORMAT or sample field at " + locus);
        String[] tokens = raw.split(":", -1);
        if (tokens.length > format.size()) throw new IOException("Excess sample fields at " + locus);
        return tokens;
    }

    static String field(String[] values, int index) {
        return index < 0 || index >= values.length ? "." : values[index];
    }

    static int hardCall(String gt, String locus) throws IOException {
        if (gt.equals(".")) return -1;
        if (gt.length()!=3 || (gt.charAt(1)!='/' && gt.charAt(1)!='|'))
            throw new IOException("Expected diploid biallelic GT or '.' on autosome at " + locus);
        char a=gt.charAt(0), b=gt.charAt(2);
        if ("01.".indexOf(a)<0 || "01.".indexOf(b)<0) throw new IOException("Invalid biallelic GT at " + locus);
        return a=='.' || b=='.' ? -1 : (a-'0')+(b-'0');
    }

    static Map<String,BigDecimal> info(String raw, String locus) throws IOException {
        Map<String,BigDecimal> found = new HashMap<>();
        for (String item : raw.split(";")) {
            int i = item.indexOf('=');
            String key = i < 0 ? item : item.substring(0,i);
            if (!key.equals("R2") && !key.equals("AF") && !key.equals("MAF")) continue;
            if (i < 0 || found.containsKey(key)) throw new IOException("Malformed or duplicate INFO/" + key + " at " + locus);
            found.put(key,number(item.substring(i+1),key.equals("MAF") ? new BigDecimal("0.5") : BigDecimal.ONE,"INFO/"+key,locus));
        }
        return found;
    }

    static BigDecimal number(String value, BigDecimal maximum, String name, String locus) throws IOException {
        if (value.equals(".")) return null;
        try {
            if (value.length()>256) throw new NumberFormatException();
            var parsed = new BigDecimal(value);
            if (Math.abs((long)parsed.scale())>4096 || parsed.signum()<0 || parsed.compareTo(maximum)>0)
                throw new NumberFormatException();
            return parsed;
        } catch (NumberFormatException e) {
            throw new IOException("Invalid "+name+" at "+locus+". Expected '.' or a finite value from 0 to "+maximum);
        }
    }

    private static Object fraction(long numerator, long denominator) {
        return denominator==0 ? NA : (double)numerator/denominator;
    }
    private static Object altAf(BigDecimal sum, long called) {
        return called==0 ? NA : sum.divide(BigDecimal.valueOf(2L*called),MathContext.DECIMAL64);
    }
    private static Object showMaf(Frequency f) { return f==null ? NA : f.value(); }
    private static Object show(BigDecimal value) { return value==null ? NA : value.toString(); }
}
