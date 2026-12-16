/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;
import java.io.*;
import java.nio.file.Path;
import java.util.*;
import org.jlinalg.pipeline.BgenVariantSource;
import org.jlinalg.pipeline.VariantBlock;

/** R040. One environment set per run, independent samples and robust errors. */
final class GemGwasCli {
    private GemGwasCli() {}

    private static final String HELP = """
            gem-gwas scan --bgen FILE --phenotypes TSV --trait COLUMN --type quantitative|binary
              --exposures LIST --out NEW [--covariates LIST] [--adjust-interactions LIST]
              [--samples TSV] [--sample-mode exact|matched] [--maf 0.001] [--max-missing 0.05] [--set-name LABEL]
            Native GEM 1.1 robust interaction scan for unrelated participants. Use a biallelic
            diploid layout-2 BGEN with sample IDs, or give sample_id in BGEN order via --samples.
            Phenotypes must have id and numeric columns. Supply disjoint comma-separated lists.
            Use 0/1 for binary outcomes. Exact matching is the default. Matched mode drops unmatched
            IDs and NA values. --set-name adds interaction-tails.tsv for rmpfr recover.
            Read WARNINGS.md for exclusions, tails and follow-up requirements.
            SKIP3. Restore missing inputs. FAIL2. Correct data or fit. See docs/gem-gwas.md.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length==0 || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            if (!args[0].equals("scan")) throw new IllegalArgumentException("Expected gem-gwas scan");
            var opts = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),
                    Set.of("bgen","phenotypes","samples","trait","type","exposures","covariates",
                            "adjust-interactions","set-name","maf","max-missing","sample-mode","out"));
            return VariantScoreAnalysis.execute("gem-gwas","scan",opts,out,err,
                    (dir,m,w) -> scan(opts,dir,m,w));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". Check gem-gwas --help.");
            return 2;
        }
    }

    private static List<String> columns(Map<String,String> opt, String key) {
        if (!opt.containsKey(key)) return List.of();
        return Arrays.stream(opt.get(key).split(",",-1)).map(String::strip).toList();
    }

    private record Panel(GemGwasModel model, int[] order) {}

    private static Panel align(List<String> ids, Path traits, List<String> names, boolean binary,
                               boolean matched, int adjust, int test, List<String> warnings) throws IOException {
        var records = new HashMap<String,double[]>();
        try (var table = open(traits,names.toArray(String[]::new))) {
            for (var row : table) {
                String id = field(row,"id");
                if (records.containsKey(id)) throw new IOException("Duplicate sample ID at row " + row.getRecordNumber());
                double[] values = new double[names.size()-1];
                boolean complete = true;
                for (int j=0;j<values.length;j++) {
                    String name = names.get(j+1);
                    String cell = field(row,name);
                    if (matched && cell.equals("NA")) complete = false;
                    else values[j] = number(cell,name);
                }
                if (binary && values[0]!=0 && values[0]!=1) throw new IOException("Use 0/1 for a binary trait");
                records.put(id,complete ? values : null);
            }
        }
        int[] order = java.util.stream.IntStream.range(0,ids.size()).filter(i -> records.get(ids.get(i))!=null).toArray();
        int n = order.length;
        if (n==0) throw new IOException("No complete samples. Check sample IDs and missing values");
        if (n!=ids.size() || n!=records.size()) {
            if (!matched) throw new IOException("Sample IDs differ. Align both files or select --sample-mode matched");
            warnings.add("Matched "+n+" complete samples from "+ids.size()+" genotypes and "+records.size()
                    +" phenotype rows. Check unmatched IDs and NA exclusions.");
        }
        double[] y = new double[n];
        double[][] x = new double[names.size()-1][n];
        boolean variation = false;
        for (int i=0;i<n;i++) {
            double[] values = records.get(ids.get(order[i]));
            y[i] = values[0];
            if (y[i]!=y[0]) variation = true;
            x[0][i] = 1;
            for (int j=1;j<x.length;j++) x[j][i] = values[j];
        }
        if (!variation) throw new IOException("No outcome variation in matched samples");
        return new Panel(new GemGwasModel(x,y,adjust,test,binary),order);
    }

    private static String[] header(int n) {
        List<String> fields = new ArrayList<>(List.of("index","variant","CHR","POS","Allele1","Allele2",
                "N_Samples","AF","Beta_Marginal","Var_Beta_Marginal"));
        for (int j=1;j<=n;j++) fields.add("Beta_Interaction_"+j);
        for (int j=1;j<=n;j++) for (int k=1;k<=n;k++) fields.add("Var_Beta_Interaction_"+j+"_"+k);
        fields.addAll(List.of("P_Value_Marginal","P_Value_Interaction","P_Value_Joint","SE_Marginal"));
        for (int j=1;j<=n;j++) fields.add("SE_Interaction_"+j);
        fields.addAll(List.of("ChiSq_Marginal","ChiSq_Interaction","ChiSq_Joint"));
        return fields.toArray(String[]::new);
    }

    private static void scan(Map<String,String> opt, Path dir, Map<String,Object> m, List<String> warnings)
            throws IOException {
        boolean binary = switch (FollowupSupport.required(opt,"type")) {
            case "quantitative" -> false;
            case "binary" -> true;
            default -> throw new IOException("Choose --type quantitative or binary");
        };
        String mode = opt.getOrDefault("sample-mode","exact");
        if (!Set.of("exact","matched").contains(mode)) throw new IOException("Choose --sample-mode exact or matched");
        double maf = number(opt.getOrDefault("maf","0.001"),"maf");
        double maxMissing = number(opt.getOrDefault("max-missing","0.05"),"max-missing");
        if (maf<0 || maf>0.5 || maxMissing<0 || maxMissing>=1)
            throw new IOException("Use --maf in [0,0.5] and --max-missing in [0,1)");
        String label = opt.get("set-name");
        if (label!=null && !label.matches("[A-Za-z0-9_.-]+")) throw new IOException("Use a simple --set-name label");
        var adjust = columns(opt,"adjust-interactions");
        var exposures = columns(opt,"exposures");
        var names = new ArrayList<>(List.of("id",FollowupSupport.required(opt,"trait")));
        names.addAll(adjust);
        names.addAll(exposures);
        names.addAll(columns(opt,"covariates"));
        if (exposures.isEmpty() || names.stream().anyMatch(String::isBlank) || new HashSet<>(names).size()!=names.size())
            throw new IOException("Supply nonempty exposures and distinct column names across all roles");

        var bg = input(opt,"bgen");
        var ph = input(opt,"phenotypes");
        var hashes = new LinkedHashMap<String,String>();
        hashes.put("bgen",bg.sha256());
        hashes.put("phenotypes",ph.sha256());
        List<String> ids = null;
        if (opt.containsKey("samples")) {
            var pin = input(opt,"samples");
            ids = new ArrayList<>();
            try (var t = open(pin.path(),"sample_id")) {
                for (var row : t) ids.add(field(row,"sample_id"));
            }
            pin.check();
            hashes.put("samples",pin.sha256());
        }
        m.put("gem_input_sha256",hashes);
        m.put("robust",true);
        m.put("exposure_order",exposures);
        m.put("maf_threshold",maf);
        m.put("missing_threshold",maxMissing);
        BgenVariantSource src;
        try {
            src = new BgenVariantSource(bg.path(),ids);
        } catch (IOException ex) {
            if (ids==null && ex.getMessage()!=null && ex.getMessage().contains("no embedded sample IDs"))
                throw new VariantScoreAnalysis.Unavailable("Supply --samples with sample_id in BGEN order");
            throw ex;
        }
        if (ids!=null && !ids.equals(src.metadata().sampleIds()))
            throw new IOException("External sample order differs from embedded BGEN IDs");
        var panel = align(src.metadata().sampleIds(),ph.path(),names,binary,mode.equals("matched"),
                adjust.size(),exposures.size(),warnings);
        int n = panel.order().length;
        m.put("matched_samples",n);
        long scanned=0, tested=0, singular=0, filled=0, zeroTail=0, undefined=0, significant=0;
        try (var in = src.open(panel.order());
             var results = output(dir,"results.tsv",header(exposures.size()));
             var tails = label==null ? null : output(dir,"interaction-tails.tsv","group","test","kind","value","aux");
             var skips = output(dir,"excluded.tsv","index","variant","reason")) {
            VariantBlock block;
            while ((block=in.read(1))!=null) {
                var v = block.variants().get(0);
                scanned++;
                if (!v.genomic() || v.referenceAllele().equals(v.alternateAllele()) || v.genotypeMetadata().nonDiploidSamples()>0)
                    throw new IOException("Check diploid biallelic metadata at BGEN record "+scanned);
                double[] g = v.dosages();
                int observed = 0;
                double total = 0;
                for (double d : g) {
                    if (Double.isNaN(d)) continue;
                    if (!(d>=0 && d<=2)) throw new IOException("Invalid dosage at BGEN record "+scanned);
                    total += d;
                    observed++;
                }
                if (observed==0 || (n-observed)/(double)n>maxMissing) {
                    skips.printRecord(scanned,v.id(),"missingness");
                    continue;
                }
                double af = total/(2*observed);
                if (af<maf || af>1-maf) {
                    skips.printRecord(scanned,v.id(),"frequency");
                    continue;
                }
                GemGwasModel.Result r;
                try {
                    r = panel.model().test(g,2*af);
                } catch (GemGwasModel.Singular e) {
                    skips.printRecord(scanned,v.id(),e.getMessage());
                    singular++;
                    continue;
                }
                var row = new ArrayList<Object>(List.of(scanned,v.id(),v.chromosome(),v.position(),
                        v.referenceAllele(),v.alternateAllele(),observed,af,r.marginal(),r.variance()));
                for (double b : r.effects()) row.add(b);
                for (double[] values : r.covariance()) for (double value : values) row.add(value);
                row.addAll(List.of(r.pM(),r.pI(),r.pJ(),Math.sqrt(r.variance())));
                for (int j=0;j<exposures.size();j++) row.add(Math.sqrt(r.covariance()[j][j]));
                row.addAll(List.of(r.statM(),r.statI(),r.statM()+r.statI()));
                results.printRecord(row.toArray());
                if (tails!=null && r.statI()>0)
                    tails.printRecord(bg.sha256()+"_"+scanned,label,"chisq",r.statI(),exposures.size());
                tested++;
                if (observed<n) filled++;
                if (r.pM()==0 || r.pI()==0 || r.pJ()==0) zeroTail++;
                if (Double.isNaN(r.pM()) || Double.isNaN(r.pI()) || Double.isNaN(r.pJ())) undefined++;
                if (binary && r.pI()<5e-8) significant++;
            }
        }
        bg.check();
        ph.check();
        m.put("records_scanned",scanned);
        m.put("records_tested",tested);
        m.put("records_singular",singular);
        if (scanned!=src.metadata().variantCount()) throw new IOException("Incomplete BGEN scan");
        if (tested==0 && singular>0) throw new IOException("No estimable variants. Inspect genotype and interaction rank");
        if (tested==0) throw new VariantScoreAnalysis.Unavailable("No eligible variants. Check BGEN, frequency and missingness filters");
        if (tested<scanned) warnings.add((scanned-tested)+" records excluded ("+singular+" unstable fits). Inspect excluded.tsv.");
        if (filled>0) warnings.add(filled+" tests included missing dosage. "+(binary
                ? "GEM 1.1 substitutes the unweighted mean after logistic weighting. Recheck with --max-missing 0 before inference."
                : "Missing cells used the observed mean. Review sample counts."));
        if (zeroTail>0) warnings.add("Probability underflow. Recompute extreme tails from the reported chi-square statistics.");
        if (undefined>0) warnings.add("GEM reports NaN for a zero statistic. Undefined interactions are omitted from the optional tail file. Inspect these rows separately.");
        if (significant>0) warnings.add("Run separate Firth logistic follow-up for "+significant+" binary interaction hits below 5e-8.");
    }
}
