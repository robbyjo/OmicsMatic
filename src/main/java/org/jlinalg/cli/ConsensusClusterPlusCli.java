/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.FollowupSupport.integer;

/** R040. Cluster questionnaire items using the historical R package and audit its stability estimates. */
final class ConsensusClusterPlusCli {
    private ConsensusClusterPlusCli() {}

    private static final String HELP = """
            consensusclusterplus --input TSV --rscript FILE --out NEW [--max-k 10] [--reps 100]
              [--item-fraction 0.8] [--seed 1234] [--adjust none|age-sex] [--reverse ITEM]
              [--inner ward.D2|ward.D|average] [--final ward.D2|ward.D|average]
              [--scores-k K] [--pc-source input|residuals] [--pc-scale correlation|covariance] [--timeout 3600]
            Cluster item columns. First column id, then age and binary sex for --adjust age-sex,
            then numeric item columns. Supply a complete matrix with frequencies already encoded.
            Uses 1 - Pearson correlation and ConsensusClusterPlus 1.50.0. Inspect assignments.tsv, area.tsv
            and consensus.pdf before selecting K. Optional PC1 scores omit values beyond three SD.
            SKIP3. Install the indicated runtime where allowed or restore inputs. FAIL2. Correct the data,
            settings or clustering failure. Retry in a fresh directory. See docs/consensusclusterplus.md.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length==0 || args[0].equals("help") || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            var opts = FollowupSupport.options(args,Set.of("input","out","rscript","max-k","reps","item-fraction",
                    "seed","adjust","reverse","inner","final","scores-k","pc-source","pc-scale","timeout"));
            return VariantScoreAnalysis.execute("consensusclusterplus","items",opts,out,err,
                    (dir,m,w) -> analyze(opts,dir,m,w));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". Check consensusclusterplus --help and retry.");
            return 2;
        }
    }

    private static String choice(Map<String,String> opts, String key, String... values) throws IOException {
        String v = opts.getOrDefault(key,values[0]);
        if (!Arrays.asList(values).contains(v)) throw new IOException("Choose --"+key+" from "+Arrays.toString(values));
        return v;
    }

    private record Panel(List<String> ids, List<String> items, int reverse) {}

    private static Panel prepare(Path file, Path matrix, boolean adjust, String reverse) throws IOException {
        List<String> ids = new ArrayList<>();
        Set<String> seen = new HashSet<>();
        List<String> reserved = adjust ? List.of("id","age","sex") : List.of("id");
        try (var input = open(file,"id"); var data = Files.newBufferedWriter(matrix)) {
            List<String> header = input.getHeaderNames();
            if (new HashSet<>(header).size()!=header.size() || header.stream().anyMatch(String::isBlank)
                    || header.size()<reserved.size()+3 || !header.subList(0,reserved.size()).equals(reserved))
                throw new IOException("Begin the header with "+reserved+" and provide at least three unique item columns");
            List<String> items = List.copyOf(header.subList(reserved.size(),header.size()));
            int flip = reverse==null ? 0 : items.indexOf(reverse)+1;
            if (reverse!=null && flip==0) throw new IOException("Choose an exact item column for --reverse");
            double[] first = new double[header.size()];
            boolean[] varied = new boolean[header.size()];
            for (var row : input) {
                String id = field(row,"id");
                if (!seen.add(id)) throw new IOException("Duplicate id at record "+row.getRecordNumber());
                ids.add(id);
                for (int j=1; j<header.size(); j++) {
                    String col = header.get(j);
                    double x = number(field(row,col),col+" at record "+row.getRecordNumber());
                    if (adjust && j==2 && x!=0 && x!=1) throw new IOException("Encode sex as 0 or 1");
                    if (ids.size()==1) first[j]=x;
                    else if (x!=first[j]) varied[j]=true;
                    if (j>1) data.write('\t');
                    data.write(Double.toString(x));
                }
                data.newLine();
            }
            if (ids.size()<(adjust ? 8 : 3)) throw new IOException("Too few complete rows for the requested adjustment");
            for (int i=1; i<header.size(); i++) if (!varied[i]) throw new IOException("Constant column "+header.get(i));
            return new Panel(ids,items,flip);
        }
    }

    private static void analyze(Map<String,String> opt, Path dir, Map<String,Object> meta,
                                List<String> warnings) throws Exception {
        String adjust = choice(opt,"adjust","none","age-sex");
        String inner = choice(opt,"inner","ward.D2","ward.D","average");
        String outer = choice(opt,"final","ward.D2","ward.D","average");
        String pcs = choice(opt,"pc-source","input","residuals");
        String scale = choice(opt,"pc-scale","correlation","covariance");
        int k = integer(opt,"max-k",10,3,Integer.MAX_VALUE);
        int chosen = opt.containsKey("scores-k") ? integer(opt,"scores-k",0,2,k) : 0;
        if (chosen==0 && (opt.containsKey("pc-source") || opt.containsKey("pc-scale")))
            throw new IOException("Set --scores-k to use PCA options");
        if (pcs.equals("residuals") && adjust.equals("none")) throw new IOException("Use --adjust age-sex for residual PC1");
        int reps = integer(opt,"reps",100,1,Integer.MAX_VALUE);
        int seed = integer(opt,"seed",1234,0,Integer.MAX_VALUE);
        int timeout = integer(opt,"timeout",3600,1,Integer.MAX_VALUE);
        double fraction = FollowupSupport.number(opt,"item-fraction",0.8);
        if (!(fraction>0 && fraction<=1)) throw new IOException("Use --item-fraction in (0,1]");
        Pin data = input(opt,"input");
        Path tmp = Files.createDirectory(dir.resolve("fit"));
        Panel p = prepare(data.path(),tmp.resolve("matrix.txt"),adjust.equals("age-sex"),opt.get("reverse"));
        int n = p.ids.size(), m = p.items.size();
        if (Math.floor(m*fraction)<k) throw new IOException("Reduce --max-k or raise --item-fraction to sample at least "+k+" items");
        data.check();
        String need = "Supply --rscript FILE and install ConsensusClusterPlus 1.50.0 with its dependencies where permitted. See docs/consensusclusterplus.md";
        Path exe = Path.of(opt.getOrDefault("rscript","")).toAbsolutePath().normalize();
        if (!Files.isRegularFile(exe) || !Files.isExecutable(exe)) throw new VariantScoreAnalysis.Unavailable(need);
        Pin runtime = Pin.read(exe);
        Files.writeString(tmp.resolve("fit.R"),ConsensusClusterPlusFit.SCRIPT);
        var args = List.of(exe.toString(),"--vanilla","fit.R",""+n,""+m,""+k,""+reps,""+fraction,""+seed,
                adjust,""+p.reverse,inner,outer,""+chosen,pcs,scale);
        Path log = dir.resolve("runtime.log");
        int code = process(args,log,tmp,timeout);
        runtime.check();
        if (code==3) throw new VariantScoreAnalysis.Unavailable(need+". "+diagnostic(log));
        Path pdf = tmp.resolve("figures/consensus.pdf");
        if (code!=0 || !Files.isRegularFile(pdf) || Files.size(pdf)==0 || !Files.isRegularFile(tmp.resolve("versions.txt")))
            throw new IOException("Incomplete clustering. Check correlations, design rank and runtime. "+diagnostic(log));
        var versions = Files.readAllLines(tmp.resolve("versions.txt"));
        if (versions.size()!=3 || !versions.get(0).startsWith("R version ") || !versions.get(1).equals("ConsensusClusterPlus 1.50.0"))
            throw new IOException("Unexpected R version report. "+need);
        meta.put("runtime",versions);
        meta.put("sha256",Map.of("input",data.sha256(),"rscript",runtime.sha256(),"fit_script",FollowupSupport.hash(tmp.resolve("fit.R"))));
        meta.put("rows",n);
        meta.put("items",m);
        meta.put("clustering",Map.of("max_k",k,"reps",reps,"fraction",fraction,"seed",seed,
                "adjust",adjust,"inner",inner,"final",outer,"reverse_column",p.reverse,"distance","1 - Pearson"));
        if (chosen>0) meta.put("pc1",Map.of("k",chosen,"source",pcs,"scale",scale));
        warnings.add("R040 did not specify all resampling and Ward options. Record the settings and review CDF stability and item tracking before selecting k.");
        try (var lines = Files.lines(log)) {
            if (lines.anyMatch(line -> !line.isBlank() && !Set.of("end fraction","clustered").contains(line.strip())))
                warnings.add("Additional R messages were recorded. Inspect runtime.log before interpreting the fit.");
        }
        if (chosen>0) warnings.add("Check the chosen PC1 source, scaling, loadings and orientation against your study.");
        try {
            ConsensusClusterPlusAudit.read(tmp,dir,p.items,p.ids,k,reps,(int)Math.floor(m*fraction),chosen,warnings);
        } catch (NoSuchFileException x) {
            throw new IOException("Missing clustering product. Inspect the R process diagnostics",x);
        }
        Files.move(pdf,dir.resolve("consensus.pdf"));
        data.check();
        FollowupSupport.removeTree(tmp);
    }
}
