/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.FollowupSupport.required;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** R015. The archived workflow's rlm tests and the article's named robustbase package are distinct. */
final class RobustEqtlCli {
    private RobustEqtlCli() {}

    static final String HELP = """
            robust-eqtl --engine released|robustbase --input TSV --variants TSV --region LABEL --gene LABEL
              --chr 1..22 --tss BP --rscript FILE --out NEW [--seed 70892] [--timeout-seconds 3600]
            One gene and region per run. Input columns: id, fold (1..4), expression, then effect-allele dosages.
            Variant columns: variant, chromosome, position, effect_allele, other_allele. Use one genome build.
            released uses MASS::rlm and sfsmisc 1.1-20. robustbase 0.99-4-1 uses lmrob and its own t test.
            Read WARNINGS.md about the discrepancy and overlapping training folds. See docs/robust-eqtl.md.
            SKIP3: restore missing inputs or install dependencies where allowed. FAIL2: correct data or fit.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args[0].equals("help") || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            var opts = FollowupSupport.options(args, Set.of("input","variants","gene","region","chr","tss",
                    "engine","rscript","out","seed","timeout-seconds"));
            return VariantScoreAnalysis.execute("robust-eqtl","cis",opts,out,err,
                    (dir,m,w) -> analyze(opts,dir,m,w));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". Check robust-eqtl --help and retry.");
            return 2;
        }
    }

    record Site(String id, int chr, int bp, String effect, String other) {}
    private record Sample(int fold, double y, double[] x) {}
    private record Fit(double beta, double se, double t, double stat, double p) {}

    private static String label(String s) throws IOException {
        if (s.isBlank() || !s.equals(s.strip()) || s.codePoints().anyMatch(Character::isISOControl))
            throw new IOException("Check identifiers for empty values, control characters or surrounding spaces");
        return s;
    }

    private static int chr(String s) throws IOException {
        int c = positive(s,"chromosome");
        if (c > 22) throw new IOException("Use autosomes 1 through 22");
        return c;
    }

    private static Map<String,Site> sites(Path file) throws IOException {
        var result = new LinkedHashMap<String,Site>();
        try (var t = open(file,"variant","chromosome","position","effect_allele","other_allele")) {
            for (var r : t) {
                String id = label(field(r,"variant"));
                var site = new Site(id,chr(field(r,"chromosome")),positive(field(r,"position"),"position"),
                        label(field(r,"effect_allele")),label(field(r,"other_allele")));
                if (site.effect.equalsIgnoreCase(site.other) || result.putIfAbsent(id,site) != null)
                    throw new IOException("Check allele coding and duplicate variant IDs for " + id);
            }
        }
        return result;
    }

    private static void analyze(Map<String,String> opts, Path dir, Map<String,Object> m,
                                List<String> warnings) throws Exception {
        String engine = required(opts,"engine");
        boolean released = engine.equals("released");
        if (!released && !engine.equals("robustbase")) throw new IOException("Choose released or robustbase explicitly");
        if (released && opts.containsKey("seed")) throw new IOException("Only robustbase accepts --seed");
        String gene = label(required(opts,"gene")), region = label(required(opts,"region"));
        int chromosome = chr(required(opts,"chr")), tss = positive(required(opts,"tss"),"tss");
        int seed = positive(opts.getOrDefault("seed","70892"),"seed");
        int timeout = positive(opts.getOrDefault("timeout-seconds","3600"),"timeout-seconds");
        var input = input(opts,"input");
        var variants = input(opts,"variants");
        m.put("input_sha256",input.sha256());
        m.put("variants_sha256",variants.sha256());
        m.put("engine",engine);
        m.put("gene",gene);
        m.put("region",region);
        m.put("chromosome",chromosome);
        m.put("tss",tss);
        if (!released) m.put("seed",seed);
        var byId = sites(variants.path());
        var cis = new ArrayList<Site>();
        var samples = new ArrayList<Sample>();
        int[] sizes = new int[4];
        var keep = new ArrayList<Integer>();
        try (var t = open(input.path(),"id","fold","expression");
             var excluded = output(dir,"excluded.tsv","variant","reason")) {
            List<String> headers = t.getHeaderNames();
            if (headers.size() < 4 || !headers.subList(0,3).equals(List.of("id","fold","expression"))
                    || !byId.keySet().equals(new HashSet<>(headers.subList(3,headers.size()))))
                throw new IOException("Start with id, fold, expression, then exactly the annotated variant IDs");
            for (String id : headers.subList(3,headers.size())) {
                Site v = byId.get(id);
                if (v.chr == chromosome && Math.abs(v.bp - tss) <= 1_000_000) cis.add(v);
                else excluded.printRecord(id,"outside_cis_window");
            }
            if (cis.isEmpty()) throw new IOException("No variants within 1 Mb of the specified TSS");
            var ids = new HashSet<String>();
            for (var r : t) {
                if (!ids.add(label(field(r,"id")))) throw new IOException("Repeated sample ID");
                int f = positive(field(r,"fold"),"fold");
                if (f > 4) throw new IOException("Use folds 1 through 4");
                sizes[f-1]++;
                double[] x = new double[cis.size()];
                for (int i=0; i<x.length; i++) {
                    String v = field(r,cis.get(i).id);
                    x[i] = v.equals("NA") ? Double.NaN : number(v,"dosage");
                    if (x[i] < 0 || x[i] > 2) throw new IOException("Use effect-allele dosages in [0,2] or NA");
                }
                samples.add(new Sample(f,number(field(r,"expression"),"expression"),x));
            }
            for (int n : sizes) if (n == 0 || samples.size()-n < 3)
                throw new IOException("Require four nonempty folds with at least three training rows each");
            for (int i=0; i<cis.size(); i++) {
                String reason = exclusion(samples,i);
                if (reason == null) keep.add(i);
                else excluded.printRecord(cis.get(i).id,reason);
            }
            if (keep.isEmpty()) throw new IOException("No complete cis variant varies in all four training sets");
        }
        input.check();
        variants.check();
        m.put("fold_sizes",Arrays.stream(sizes).boxed().toList());
        m.put("variants_tested",keep.size());
        m.put("variants_excluded",byId.size()-keep.size());
        if (byId.size() != keep.size()) warnings.add("Review the cis window, missingness and training variation. " + (byId.size()-keep.size()) + " variants excluded.");
        warnings.add(released
                ? "The released code uses MASS::rlm and sfsmisc::f.robftest. The article names robustbase instead."
                : "The article names robustbase. This lmrob sensitivity analysis uses its own t test. The released sfsmisc F test requires MASS::rlm.");
        warnings.add("Training folds overlap. Treat pooled standard errors and P values as descriptive study outputs only.");
        String need = released ? "MASS and sfsmisc 1.1-20" : "robustbase 0.99-4-1 and DEoptimR";
        String action = "Install " + need + " where permitted and supply --rscript FILE. See docs/robust-eqtl.md";
        Path rscript = Path.of(opts.getOrDefault("rscript","")).toAbsolutePath().normalize();
        if (!Files.isRegularFile(rscript) || !Files.isExecutable(rscript)) throw new VariantScoreAnalysis.Unavailable(action);
        Path tmp = Files.createDirectory(dir.resolve("runtime"));
        try (var numbers = Files.newBufferedWriter(tmp.resolve("data.tsv"))) {
            for (Sample s : samples) {
                numbers.write(s.fold + "\t" + s.y);
                for (int i : keep) numbers.write("\t" + s.x[i]);
                numbers.newLine();
            }
        }
        Files.writeString(tmp.resolve("fit.R"),RobustEqtlR.SOURCE);
        m.put("script_sha256",FollowupSupport.hash(tmp.resolve("fit.R")));
        Path log = dir.resolve("runtime.log");
        int code = process(List.of(rscript.toString(),"--vanilla","fit.R",engine,""+seed),log,tmp,timeout);
        if (code == 3) throw new VariantScoreAnalysis.Unavailable(action + ". " + diagnostic(log));
        if (code != 0 || !Files.isRegularFile(tmp.resolve("runtime.txt")) || !Files.isRegularFile(tmp.resolve("fits.tsv")))
            throw new IOException("Incomplete fit. Check training variation, convergence and installed packages. " + diagnostic(log));
        var info = Files.readAllLines(tmp.resolve("runtime.txt"));
        if (info.size()!=3 || !info.get(0).startsWith("R version ") ||
                !info.get(1).equals(released ? "sfsmisc 1.1.20" : "robustbase 0.99.4.1") ||
                !info.get(2).startsWith(released ? "MASS " : "DEoptimR "))
            throw new IOException("Unexpected R runtime. " + action);
        m.put("runtime",info);
        writeResults(dir,tmp,region,gene,released,keep.stream().map(cis::get).toList(),sizes,samples.size(),warnings);
        if (Files.size(log)>0) warnings.add("Inspect runtime.log for R diagnostics. " + diagnostic(log));
        input.check();
        variants.check();
        FollowupSupport.removeTree(tmp);
    }

    private static String exclusion(List<Sample> samples, int col) {
        for (Sample s : samples) if (Double.isNaN(s.x[col])) return "missing_dosage";
        for (int f=1; f<=4; f++) {
            double first = Double.NaN;
            boolean varying = false;
            for (Sample s : samples) if (s.fold != f) {
                if (Double.isNaN(first)) first = s.x[col];
                if (s.x[col] != first) { varying = true; break; }
            }
            if (!varying) return "constant_training_fold_" + f;
        }
        return null;
    }

    static void writeResults(Path dir, Path tmp, String region, String gene, boolean released,
                                     List<Site> sites, int[] sizes, int n, List<String> warnings) throws IOException {
        Fit[][] fits = new Fit[sites.size()][4];
        try (var t = open(tmp.resolve("fits.tsv"),"index","fold","n","beta","se","t","stat","p")) {
            for (var r : t) {
                int i = positive(field(r,"index"),"index")-1, f = positive(field(r,"fold"),"fold")-1;
                if (i >= sites.size() || f >= 4 || fits[i][f]!=null || positive(field(r,"n"),"n")!=n-sizes[f])
                    throw new IOException("Unexpected fold or sample count returned by R");
                var fit = new Fit(number(field(r,"beta"),"beta"),number(field(r,"se"),"se"),
                        number(field(r,"t"),"t"),number(field(r,"stat"),"stat"),number(field(r,"p"),"p"));
                if (fit.se <= 0 || fit.p < 0 || fit.p > 1 || (released && fit.stat < 0))
                    throw new IOException("Invalid uncertainty or test statistic for " + sites.get(i).id);
                fits[i][f] = fit;
            }
        }
        boolean zero = false;
        try (var folds = output(dir,"folds.tsv","region","gene","variant","effect_allele","held_out","n_train","beta","se","t","test","statistic","p");
             var result = output(dir,"results.tsv","region","gene","variant","chromosome","position","effect_allele","other_allele","meta_beta","meta_se","meta_p")) {
            for (int i=0; i<sites.size(); i++) {
                Site v = sites.get(i);
                double total = 0, weighted = 0;
                for (int f=0; f<4; f++) {
                    var fit = fits[i][f];
                    if (fit == null) throw new IOException("Incomplete fold set for " + v.id);
                    folds.printRecord(region,gene,v.id,v.effect,f+1,n-sizes[f],fit.beta,fit.se,fit.t,
                            released ? "sfsmisc_F" : "lmrob_t",fit.stat,fit.p);
                    double weight = 1/(fit.se*fit.se);
                    total += weight;
                    weighted += weight*fit.beta;
                    zero |= fit.p == 0;
                }
                double beta = weighted/total, se = Math.sqrt(1/total);
                if (!Double.isFinite(beta) || !Double.isFinite(se) || se <= 0)
                    throw new IOException("Invalid inverse-variance estimate for " + v.id);
                double p = 2*jdistlib.Normal.cumulative(-Math.abs(beta/se),0,1,true,false);
                zero |= p == 0;
                result.printRecord(region,gene,v.id,v.chr,v.bp,v.effect,v.other,beta,se,p);
            }
        }
        if (zero) warnings.add("One or more P values rounded to zero in double precision. Do not interpret these as exact zeros.");
    }
}
