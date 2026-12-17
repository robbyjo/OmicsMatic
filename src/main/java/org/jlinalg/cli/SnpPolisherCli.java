/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.math.BigDecimal;
import java.math.MathContext;
import java.nio.file.*;
import java.util.*;
import java.util.regex.Pattern;
import org.apache.commons.csv.CSVRecord;
import static org.jlinalg.cli.AnalysisFileSupport.*;

/** Human biallelic Axiom base workflow on prepared counts and cluster metrics. */
final class SnpPolisherCli {
    private SnpPolisherCli() {}
    private static final String[] METRICS = {
        "probeset_id","snpid","n_AA","n_AB","n_BB","n_NC","FLD","HomFLD","HetSO","HomRO"
    };
    private static final String[] SAMPLES = {
        "sample_id","call_rate","heterozygosity_z","sex_discordant","pca_outlier"
    };
    private static final String[] VARIANTS = {"snpid","call_rate","maf","hwe_p"};
    private static final Pattern ID = Pattern.compile("[A-Za-z0-9_][A-Za-z0-9_.:/+-]*");
    private static final String GUIDE = "MAN0018363 F, human biallelic base workflow";
    private static final String SCOPE = "Native rules on prepared statistics. No raw array calling or vendor "
            + "software execution. Check the profile in docs/literature/snp-polisher.md before use.";

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args[0].equals("--help")) {
            out.println("""
                snp-polisher classify --input metrics.tsv --out NEW
                  Human autosomal diploid biallelic probesets, one row per probeset.
                  probeset_id snpid n_AA n_AB n_BB n_NC FLD HomFLD HetSO HomRO [min_genotype_p]
                snp-polisher study-qc --samples samples.tsv --variants variants.tsv --out NEW
                  R040 Japonica NEO pre-imputation QC on prepared statistics.
                  sample_id call_rate heterozygosity_z sex_discordant pca_outlier
                  snpid call_rate maf hwe_p
                Use tab-delimited tables, rates as fractions and 0/1 flags.
                SKIP3 restore missing files. FAIL2 check schema, counts, metrics and destination.""");
            out.println(SCOPE);
            return 0;
        }
        try {
            var keys = switch (args[0]) {
                case "classify" -> Set.of("input","out");
                case "study-qc" -> Set.of("samples","variants","out");
                default -> throw new IOException("Choose classify or study-qc");
            };
            var opts = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),keys);
            return VariantScoreAnalysis.execute("snp-polisher",args[0],opts,out,err,(dir,m,w) -> {
                if (args[0].equals("classify")) classify(input(opts,"input"),dir,m,w);
                else {
                    m.put("profile","R040 J-MICC/HERPACC Japonica NEO, supplement lines 490-496");
                    screen(input(opts,"samples"),true,dir,m,w);
                    screen(input(opts,"variants"),false,dir,m,w);
                }
                w.add(SCOPE);
            });
        } catch (Exception e) {
            err.println("FAIL2. " + e.getMessage() + ". See snp-polisher --help.");
            return 2;
        }
    }

    private static String id(CSVRecord row, String column) throws IOException {
        String s = field(row,column);
        if (!ID.matcher(s).matches() || s.equalsIgnoreCase("NA"))
            throw new IOException("Check " + column + " at record " + row.getRecordNumber());
        return s;
    }

    private static int count(CSVRecord row, String column) throws IOException {
        String x = field(row,column);
        return x.equals("0") ? 0 : positive(x,column);
    }

    private static boolean flag(CSVRecord row, String name) throws IOException {
        return switch (field(row,name)) {
            case "0" -> false;
            case "1" -> true;
            default -> throw new IOException("Expected 0 or 1 for " + name);
        };
    }

    private static BigDecimal decimal(CSVRecord row, String column) throws IOException {
        try {
            BigDecimal x = new BigDecimal(field(row,column));
            if (Double.isFinite(x.doubleValue())) return x;
        } catch (NumberFormatException ignored) {}
        throw new IOException("Expected a finite decimal for " + column + " at record " + row.getRecordNumber());
    }

    private static BigDecimal fraction(CSVRecord row, String column) throws IOException {
        BigDecimal x = decimal(row,column);
        if (x.signum() < 0 || x.compareTo(BigDecimal.ONE) > 0)
            throw new IOException("Supply " + column + " as a fraction in [0,1]");
        return x;
    }

    private static BigDecimal metric(CSVRecord row, String column, boolean required) throws IOException {
        if (!required && field(row,column).equals("NA")) return null;
        return decimal(row,column);
    }

    // Axiom Rev F pp. 29 and 147-148. Declaration order is selection priority.
    enum Category {
        PolyHighResolution, NoMinorHom, MonoHighResolution, OTV, UnexpectedGenotypeFreq,
        CallRateBelowThreshold, Other;
        boolean recommended() {
            return this == PolyHighResolution || this == NoMinorHom || this == MonoHighResolution;
        }
    }

    private record Probe(String id, String snp, int aa, int ab, int bb, int nc,
                         BigDecimal fld, BigDecimal homFld, BigDecimal hetSO, BigDecimal homRO,
                         BigDecimal genotypeP) {
        long called() { return (long)aa+ab+bb; }
        long total() { return called()+nc; }
        long minor() { return ab+2L*Math.min(aa,bb); }
        int clusters() { return Integer.signum(aa)+Integer.signum(ab)+Integer.signum(bb); }
        BigDecimal cr() {
            return BigDecimal.valueOf(100*called()).divide(BigDecimal.valueOf(total()),MathContext.DECIMAL128);
        }
        Category category() {
            // Rev F Table 18, base profile. Distinguish isolated failures from multiple issues.
            boolean lowRate = 100*called() < 95*total();
            boolean lowFld = fld != null && fld.compareTo(new BigDecimal("3.6")) < 0;
            boolean lowHet = hetSO != null && hetSO.compareTo(new BigDecimal("-0.1")) < 0;
            boolean lowHom = homRO.compareTo(switch (clusters()) {
                case 1 -> new BigDecimal("0.6");
                case 2 -> new BigDecimal("0.3");
                default -> new BigDecimal("-0.9");
            }) < 0;
            boolean unexpected = genotypeP != null && genotypeP.compareTo(new BigDecimal("1e-6")) < 0;
            if (lowFld) return Category.Other;
            if (unexpected) return lowRate || lowHet ? Category.Other : Category.UnexpectedGenotypeFreq;
            if (lowHom) return Category.Other;
            if (lowHet) return !lowRate && hetSO.compareTo(new BigDecimal("-0.3")) < 0
                    ? Category.OTV : Category.Other;
            if (lowRate) return Category.CallRateBelowThreshold;
            if (minor() < 2) return Category.MonoHighResolution;
            if (ab > 0 && (aa == 0 || bb == 0)) return Category.NoMinorHom;
            return Category.PolyHighResolution;
        }
    }

    private static Probe parse(CSVRecord row) throws IOException {
        int aa = count(row,"n_AA"), ab = count(row,"n_AB"), bb = count(row,"n_BB"), nc = count(row,"n_NC");
        if (aa == 0 && bb == 0)
            throw new IOException("Base profile needs a called homozygote at record " + row.getRecordNumber());
        boolean both = aa > 0 && bb > 0;
        var fld = metric(row,"FLD",both && ab > 0);
        var homFld = metric(row,"HomFLD",both);
        var het = metric(row,"HetSO",both && ab > 0);
        if ((!both && homFld != null) || (ab == 0 && (fld != null || het != null)))
            throw new IOException("Use NA for undefined cluster metrics at record " + row.getRecordNumber());
        return new Probe(id(row,"probeset_id"),id(row,"snpid"),aa,ab,bb,nc,fld,homFld,het,
                decimal(row,"HomRO"),row.isMapped("min_genotype_p") ? fraction(row,"min_genotype_p") : null);
    }

    private static final Comparator<BigDecimal> HIGH = Comparator.nullsLast(Comparator.reverseOrder());
    private static final Comparator<Probe> ORDER = Comparator.comparing(Probe::category)
            .thenComparing(Probe::cr,HIGH).thenComparing(Probe::fld,HIGH)
            .thenComparing(Probe::homFld,HIGH).thenComparing(Probe::hetSO,HIGH)
            .thenComparing(Probe::id);

    private static String metric(BigDecimal n) { return n == null ? "NA" : n.toString(); }

    private static void classify(Pin input, Path dir, Map<String,Object> m, List<String> w) throws Exception {
        var winners = new HashMap<String,Probe>();
        var probes = new LinkedHashMap<String,Probe>();
        try (var rows = open(input.path(),METRICS)) {
            var allowed = new HashSet<>(List.of(METRICS));
            allowed.add("min_genotype_p");
            if (!allowed.containsAll(rows.getHeaderNames()))
                throw new IOException("Use only the prepared autosomal base-profile columns in snp-polisher --help");
            for (var row : rows) {
                Probe p = parse(row);
                if (probes.putIfAbsent(p.id,p) != null) throw new IOException("Duplicate probeset_id at record " + row.getRecordNumber());
                winners.merge(p.snp,p,(a,b) -> ORDER.compare(a,b) <= 0 ? a : b);
            }
        }
        if (probes.isEmpty()) throw new IOException("Provide at least one probeset");
        input.check();
        int selected = 0;
        var groups = new EnumMap<Category,List<String>>(Category.class);
        for (Category cat : Category.values()) groups.put(cat,new ArrayList<>());
        try (var table = Files.newBufferedWriter(dir.resolve("Ps.performance.txt"));
             var recommended = Files.newBufferedWriter(dir.resolve("recommended.ps"))) {
            table.write("probeset_id\tsnpid\tCR\tFLD\tHomFLD\tHetSO\tHomRO\tnMinorAllele\tNclus\tn_AA\tn_AB\tn_BB\tn_NC"
                    + "\tmin_genotype_p\tConversionType\tBestProbeset\tBestandRecommended\n");
            recommended.write("probeset_id\n");
            for (Probe p : probes.values()) {
                Category cat = p.category();
                boolean best = p == winners.get(p.snp);
                boolean keep = best && cat.recommended();
                table.write(p.id+"\t"+p.snp+"\t"+p.cr().stripTrailingZeros().toPlainString()+"\t"+metric(p.fld)+"\t"+metric(p.homFld)
                        +"\t"+metric(p.hetSO)+"\t"+p.homRO+"\t"+p.minor()+"\t"+p.clusters()+"\t"+p.aa+"\t"+p.ab
                        +"\t"+p.bb+"\t"+p.nc+"\t"+metric(p.genotypeP)+"\t"+cat+"\t"+(best?1:0)+"\t"+(keep?1:0)+"\n");
                if (best) groups.get(cat).add(p.id);
                if (keep) {
                    selected++;
                    recommended.write(p.id+"\n");
                }
            }
        }
        for (var entry : groups.entrySet()) {
            try (var out = Files.newBufferedWriter(dir.resolve(entry.getKey()+".ps"))) {
                out.write("probeset_id\n");
                for (String name : entry.getValue()) out.write(name+"\n");
            }
        }
        m.put("profile",GUIDE);
        m.put("metrics_sha256",input.sha256());
        m.put("probesets",probes.size());
        m.put("snps",winners.size());
        m.put("recommended",selected);
        if (selected == 0) w.add("No recommended probeset. Inspect Ps.performance.txt and review cluster quality.");
        if (!groups.get(Category.OTV).isEmpty()) w.add("Candidate off-target variants in OTV.ps require review. No genotypes were changed.");
    }

    // R040, Supplementary Methods lines 490-496. This screen is separate from probeset selection.
    private static void screen(Pin input, boolean samples, Path dir, Map<String,Object> m,
                               List<String> w) throws Exception {
        String kind = samples ? "samples" : "variants";
        String[] columns = samples ? SAMPLES : VARIANTS;
        int retained = 0;
        var seen = new HashSet<String>();
        try (var rows = open(input.path(),columns);
             var out = Files.newBufferedWriter(dir.resolve(kind+".tsv"))) {
            if (rows.getHeaderNames().size() != columns.length)
                throw new IOException("Use the exact " + kind + " columns in snp-polisher --help");
            out.write(String.join("\t",columns)+"\tpass\treasons\n");
            for (var row : rows) {
                String name = id(row,columns[0]);
                if (!seen.add(name)) throw new IOException("Duplicate " + columns[0] + " at record " + row.getRecordNumber());
                var failed = new ArrayList<String>();
                if (fraction(row,"call_rate").compareTo(new BigDecimal("0.95")) < 0) failed.add("low_call_rate");
                if (samples) {
                    if (decimal(row,"heterozygosity_z").compareTo(BigDecimal.TEN) > 0) failed.add("high_heterozygosity");
                    if (flag(row,"sex_discordant")) failed.add("sex_discordant");
                    if (flag(row,"pca_outlier")) failed.add("pca_outlier");
                } else {
                    BigDecimal maf = fraction(row,"maf");
                    if (maf.compareTo(new BigDecimal("0.5")) > 0) throw new IOException("MAF cannot exceed 0.5");
                    if (maf.compareTo(new BigDecimal("0.005")) < 0) failed.add("low_maf");
                    if (fraction(row,"hwe_p").compareTo(new BigDecimal("1e-30")) < 0) failed.add("low_hwe_p");
                }
                for (String col : columns) out.write(field(row,col)+"\t");
                if (failed.isEmpty()) retained++;
                out.write(failed.isEmpty() ? "1\t.\n" : "0\t"+String.join(",",failed)+"\n");
            }
        }
        input.check();
        if (seen.isEmpty()) throw new IOException("Supply nonempty " + kind);
        if (retained == 0) w.add("No passing " + kind + ". Review the summary values and exclusion reasons.");
        m.put(kind+"_sha256",input.sha256());
        m.put(kind+"_total",seen.size());
        m.put(kind+"_pass",retained);
    }
}
