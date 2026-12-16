/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.jlinalg.pipeline.BgenVariantSource;
import org.jlinalg.pipeline.VariantRecord;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;
import static org.jlinalg.cli.BrainXcanWeights.*;

/** R024. Individual MRI predictors and variance control for supplied association statistics. */
final class BrainXcanCli {
    private BrainXcanCli() {}

    private static final String HELP = """
            brainxcan score --bgen FILE --weights PARQUET_OR_TSV --out NEW
              [--sample OXFORD_SAMPLE] [--features IDP-25056,IDP-25057]
            Native CPU scores from autosomal diploid biallelic Layout 2 BGEN with rsIDs.
            Weights start with snpid, a0, a1, chr then features. Check coverage.tsv before use.
            brainxcan calibrate --input TSV --phi TSV --n N --h2 FRACTION --out NEW
            Input has IDP and z_brainxcan. Use the matched model's IDP and phi table.
            SKIP3. Restore missing files. FAIL2. Check input format, sample IDs and model alignment.
            Inspect WARNINGS.md and docs/brainxcan.md. Use a fresh output directory for retries.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length==0 || args[0].equals("help") || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            Set<String> keys = switch (args[0]) {
                case "score" -> Set.of("bgen","weights","sample","features","out");
                case "calibrate" -> Set.of("input","phi","n","h2","out");
                default -> throw new IllegalArgumentException("Use score or calibrate");
            };
            var options = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),keys);
            return VariantScoreAnalysis.execute("brainxcan",args[0],options,out,err,(dir,m,w) -> {
                if (args[0].equals("score")) score(options,dir,m,w);
                else calibrate(options,dir,m,w);
            });
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See brainxcan --help.");
            return 2;
        }
    }

    private static List<String> samples(Path p) throws IOException {
        try (var reader = FollowupSupport.textReader(p)) {
            String h = reader.readLine(), types = reader.readLine();
            if (h==null || types==null || !h.strip().split("\\s+")[0].equals("ID_1")
                    || !types.strip().split("\\s+")[0].equals("0"))
                throw new IOException("Use an Oxford sample file with ID_1 and the second type row");
            List<String> ids = new ArrayList<>();
            for (String s; (s=reader.readLine()) != null;) ids.add(s.strip().split("\\s+")[0]);
            return ids;
        }
    }

    private static char complement(String allele) {
        return "TGCA".charAt("ACGT".indexOf(allele.charAt(0)));
    }

    static int sign(String a, String b, String x, String y) {
        if (!base(a) || !base(b) || !base(x) || !base(y) || a.equals(b) || x.equals(y)
                || complement(a)==b.charAt(0) || complement(x)==y.charAt(0)) return 0;
        if (a.equals(x) && b.equals(y) || complement(a)==x.charAt(0) && complement(b)==y.charAt(0)) return 1;
        if (a.equals(y) && b.equals(x) || complement(a)==y.charAt(0) && complement(b)==x.charAt(0)) return -1;
        return 0;
    }

    private static int accumulate(VariantRecord variant, Row row, int sign, double[][] sums) throws IOException {
        double[] g = variant.dosages();
        var ploidy = variant.genotypeMetadata().observedPloidies();
        int count = 0;
        double total = 0;
        for (int i=0; i<g.length; i++) {
            if (ploidy[i]!=2) throw new IOException("Use diploid genotypes for " + variant.id());
            if (!Double.isNaN(g[i])) {
                count++;
                total += g[i];
            }
        }
        if (count==0) throw new IOException("All dosages missing for matched SNP " + variant.id());
        double mean = total/count;
        for (int i=0; i<g.length; i++) {
            double dose = sign * (Double.isNaN(g[i]) ? mean : g[i]);
            for (int j=0; j<row.column().length; j++) sums[i][row.column()[j]] += dose*row.beta()[j];
        }
        return g.length-count;
    }

    private static void score(Map<String,String> opts, Path dir, Map<String,Object> m, List<String> w) throws Exception {
        Pin genotypes = input(opts,"bgen"), weights = input(opts,"weights");
        Pin sample = opts.containsKey("sample") ? input(opts,"sample") : null;
        var supplied = sample==null ? null : samples(sample.path());
        var src = BgenVariantSource.byRsid(genotypes.path(),supplied);
        var ids = src.metadata().sampleIds();
        if (ids.isEmpty() || ids.stream().anyMatch(String::isBlank) || new HashSet<>(ids).size()!=ids.size()
                || supplied!=null && !ids.equals(supplied))
            throw new IOException("Require unique sample IDs in identical BGEN and Oxford order");
        var model = BrainXcanWeights.load(weights.path(),opts.get("features"));
        int width = model.traits.size();
        double[][] scores = new double[ids.size()][width];
        int[] used = new int[width];
        int excluded = 0, flipped = 0, matches = 0;
        long imputed = 0;
        Set<Key> seen = new HashSet<>();
        try (var reader = src.open(); var audit = output(dir,"variants.tsv","chr","snpid","direction","imputed")) {
            for (var block=reader.read(20); block!=null; block=reader.read(20)) {
                for (var v : block.variants()) {
                    var key = new Key(chromosome(v.chromosome()),v.id());
                    Row row = model.bySnp.get(key);
                    if (row==null) continue;
                    if (!seen.add(key)) throw new IOException("Duplicate matched BGEN rsID " + key);
                    int direction = sign(v.referenceAllele(),v.alternateAllele(),row.a0(),row.a1());
                    if (direction==0) {
                        excluded++;
                        audit.printRecord(key.chr(),key.id(),"excluded",0);
                        continue;
                    }
                    if (direction<0) flipped++;
                    int fills = accumulate(v,row,direction,scores);
                    imputed += fills;
                    matches++;
                    for (int col : row.column()) used[col]++;
                    audit.printRecord(key.chr(),key.id(),direction,fills);
                }
            }
        }
        if (matches==0 || Arrays.stream(used).sum()==0)
            throw new IOException("No usable nonzero weights. Check BGEN rsIDs, autosomes and allele alignment");
        int missing = model.bySnp.size()-seen.size(), empty = 0;
        try (var coverage = output(dir,"coverage.tsv","IDP","used_nonzero","model_nonzero")) {
            for (int col=0; col<width; col++) {
                coverage.printRecord(model.traits.get(col),used[col],model.nonzero[col]);
                if (used[col]==0) empty++;
            }
        }
        var header = new ArrayList<>(List.of("indiv"));
        header.addAll(model.traits);
        try (var table = output(dir,"predictions.tsv",header.toArray(String[]::new))) {
            for (int i=0; i<ids.size(); i++) {
                Object[] values = new Object[width+1];
                values[0] = ids.get(i);
                for (int j=0; j<width; j++) values[1+j] = used[j]==0 ? "NA" : scores[i][j];
                table.printRecord(values);
            }
        }
        m.put("model_sha256",weights.sha256());
        m.put("bgen_sha256",genotypes.sha256());
        if (sample!=null) { m.put("sample_sha256",sample.sha256()); sample.check(); }
        m.put("score_counts",Map.of("sample_count",ids.size(),"aligned",matches,"flipped",flipped,
                "excluded",excluded,"absent",missing,"imputed",imputed,"unsupported_traits",empty));
        if (excluded+missing+empty > 0) w.add(excluded+" ambiguous or incompatible SNPs, "+missing+
                " absent model variants, "+empty+" features without nonzero matches (NA). Inspect coverage.tsv and variants.tsv.");
        if (imputed > 0) w.add(imputed+" missing dosages replaced by the observed SNP mean. Review variants.tsv.");
        genotypes.check();
        weights.check();
    }

    private static void calibrate(Map<String,String> opts, Path dir, Map<String,Object> m, List<String> w)
            throws IOException {
        var data = input(opts,"input");
        var phi = input(opts,"phi");
        int n = positive(FollowupSupport.required(opts,"n"),"n");
        double h = number(FollowupSupport.required(opts,"h2"),"h2");
        if (h<0 || h>1) throw new IOException("Set h2 between 0 and 1");
        Map<String,Double> factors = new HashMap<>();
        try (var table = open(phi.path(),"IDP","phi")) {
            for (var row : table) {
                String id = field(row,"IDP");
                double factor = number(field(row,"phi"),"phi");
                if (factor<0 || factors.putIfAbsent(id,factor)!=null)
                    throw new IOException("Expected one nonnegative phi per IDP. Check " + id);
            }
        }
        Set<String> seen = new HashSet<>();
        int missing = 0;
        try (var table = open(data.path(),"IDP","z_brainxcan");
             var results = output(dir,"results.tsv","IDP","z_brainxcan","phi","varz_vc","z_adj_vc","pval_adj_vc")) {
            for (var row : table) {
                String id = field(row,"IDP");
                if (!seen.add(id)) throw new IOException("Duplicate statistic for " + id);
                double z = number(field(row,"z_brainxcan"),"z_brainxcan");
                Double factor = factors.get(id);
                if (factor==null) {
                    missing++;
                    results.printRecord(id,z,"NA","NA","NA","NA");
                    continue;
                }
                double variance = 1 + factor * n * h;
                if (!Double.isFinite(variance)) throw new IOException("Variance overflow for "+id);
                double corrected = z / Math.sqrt(variance);
                double p = org.apache.commons.math3.special.Erf.erfc(Math.abs(corrected)/Math.sqrt(2));
                results.printRecord(id,z,factor,variance,corrected,p);
            }
        }
        if (missing==seen.size()) throw new IOException("Match the model IDP identifiers to the phi file");
        if (missing>0) w.add(missing+" IDPs without phi. Uncalibrated rows have NA. Check the model version.");
        m.put("association_sha256",data.sha256());
        m.put("phi_sha256",phi.sha256());
        m.put("calibrated",seen.size()-missing);
        data.check();
        phi.check();
    }
}
