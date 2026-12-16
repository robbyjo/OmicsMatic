/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;

import static org.jlinalg.cli.AnalysisFileSupport.*;

/** Original lcmm and lavaan fits for repeated measurements or trajectory mediation. */
final class GrowthModelsCli {
    private GrowthModelsCli() {}

    static final String HELP = """
            growth-models OPERATION --input TSV --rscript FILE --out NEW [--timeout 3600]
              growth --times 0,2,4,7
                lavaan 0.6-19 linear latent intercept and slope for one stratum.
              mixture --times 0,2,4,7 [--max-classes 4] [--starts 10] [--lcmm 2.1.0|2.2.1] [--seed 123]
                lcmm mixed model comparison, class curves and probabilities.
                Both operations need id then ordered numeric visits, NA for missing.
              mediation [--bootstrap 5000] [--seed 123]
                lavaan 0.6-19 linear mediation. Complete id, outcome, exposure, mediator
                and optional numeric adjustment columns. See docs/growth-models.md.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length==0 || Set.of("help","--help","-h").contains(args[0])) {
            out.print(HELP);
            return 0;
        }
        try {
            String op=args[0];
            String extra=switch (op) {
                case "growth" -> "times";
                case "mixture" -> "times seed max-classes starts lcmm";
                case "mediation" -> "seed bootstrap";
                default -> throw new IllegalArgumentException("Unknown operation "+op);
            };
            var opts=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),
                    Set.of(("input out rscript timeout "+extra).split(" ")));
            return VariantScoreAnalysis.execute("growth-models",op,opts,out,err,
                    (dir,manifest,warnings) -> fit(op,opts,dir,manifest,warnings));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. "+ex.getMessage()+". See growth-models --help.");
            return 2;
        }
    }

    private static void fit(String op, Map<String,String> opts, Path dir,
                            Map<String,Object> meta, List<String> warnings) throws Exception {
        boolean mix=op.equals("mixture"), med=op.equals("mediation");
        String pkg=mix?"lcmm":"lavaan";
        String version=mix?opts.getOrDefault("lcmm","2.1.0"):"0.6-19";
        if (mix && !Set.of("2.1.0","2.2.1").contains(version)) throw new IOException("Use --lcmm 2.1.0 or 2.2.1");
        int seconds=FollowupSupport.integer(opts,"timeout",3600,1,604800);
        int seed=FollowupSupport.integer(opts,"seed",123,0,Integer.MAX_VALUE);
        int classes=FollowupSupport.integer(opts,"max-classes",4,2,4);
        int reps=med?FollowupSupport.integer(opts,"bootstrap",5000,100,1000000)
                :FollowupSupport.integer(opts,"starts",10,1,1000);
        var pin=input(opts,"input");
        meta.put("input_sha256",pin.sha256());
        meta.put("required_package",pkg+" "+version);
        if (mix || med) {
            meta.put("seed",seed);
            meta.put(mix?"starts":"bootstrap",reps);
        }
        if (mix) meta.put("max_classes",classes);
        Path tmp=Files.createDirectory(dir.resolve("runtime"));
        List<String> ids=prepare(pin.path(),tmp,opts,med,meta);
        pin.check();
        if (mix && ids.size()<=classes) throw new IOException("Need more individuals than classes");
        String msg="Install R with "+pkg+" "+version+" and its dependencies if permitted, and specify --rscript FILE. "
                +"Otherwise skip this analysis. See docs/growth-models.md";
        Path r=Path.of(opts.getOrDefault("rscript","")).toAbsolutePath().normalize();
        if (!Files.isRegularFile(r) || !Files.isExecutable(r)) throw new VariantScoreAnalysis.Unavailable(msg);
        Path script=Files.writeString(tmp.resolve("fit.R"),GrowthModelsR.SCRIPT);
        meta.put("script_sha256",FollowupSupport.hash(script));
        Path log=dir.resolve("runtime.log");
        int status=process(List.of(r.toString(),"--vanilla","fit.R",op,version,
                ""+seed,""+reps,""+classes),log,tmp,seconds);
        if (status==3) throw new VariantScoreAnalysis.Unavailable(msg);
        if (status!=0 || !Files.isRegularFile(tmp.resolve("receipt.txt")))
            throw new IOException(pkg+" fit failed. Check input variation, sample size and convergence. "+diagnostic(log));
        var receipt=Files.readAllLines(tmp.resolve("receipt.txt"));
        if (receipt.size()!=5 || !receipt.subList(0,3).equals(List.of(op,pkg,version))
                || !receipt.get(3).startsWith("R version ") || !receipt.get(4).equals(""+ids.size()))
            throw new IOException("Unexpected R version receipt or subject count");
        meta.put("runtime",receipt.get(3));
        if (Files.size(log)>0) warnings.add("Read runtime.log for R diagnostics before interpreting results.");
        List<String> exports=mix?List.of("starts.tsv","criteria.tsv","curves.tsv","posterior.tsv")
                :med?List.of("results.tsv"):List.of("results.tsv","fit.tsv");
        for (String name:exports) {
            Path file=tmp.resolve(name);
            if (!Files.isRegularFile(file) || Files.size(file)==0) throw new IOException("Incomplete R export "+name);
        }
        if (mix) {
            GrowthModelsMixture.validate(tmp,dir,ids,classes,reps,warnings);
            warnings.add("Review class sizes, entropy, trajectory shapes and stability across seeds. Lowest eligible BIC is only a starting point.");
        } else {
            checkParameters(tmp,med);
            Files.move(tmp.resolve("results.tsv"),dir.resolve("results.tsv"));
            if (!med) Files.move(tmp.resolve("fit.tsv"),dir.resolve("fit.tsv"));
            else warnings.add("Numeric class coding treats membership as observed. Bootstrap intervals omit assignment uncertainty. Associations alone cannot establish causality.");
        }
        FollowupSupport.removeTree(tmp);
    }

    private static List<String> prepare(Path path, Path tmp, Map<String,String> opts, boolean med,
                                        Map<String,Object> meta) throws IOException {
        Set<String> keys=new LinkedHashSet<>();
        int missing=0;
        try (var t=open(path,"id"); var w=Files.newBufferedWriter(tmp.resolve("matrix.tsv"))) {
            List<String> names=t.getHeaderNames();
            int p=names.size()-1;
            if (p<3 || !names.get(0).equals("id") || names.stream().anyMatch(String::isBlank))
                throw new IOException("Supply id first and at least three named numeric columns");
            if (med) {
                if (!names.subList(1,4).equals(List.of("outcome","exposure","mediator")))
                    throw new IOException("Expected id, outcome, exposure, mediator then adjustment columns");
            } else {
                var times=new ArrayList<Double>();
                for (String value:FollowupSupport.required(opts,"times").split(",",-1)) {
                    double time=number(value,"visit time");
                    if (!times.isEmpty() && time<=times.get(times.size()-1)) throw new IOException("Use strictly increasing times");
                    times.add(time);
                }
                if (times.size()!=p) throw new IOException("Supply one time per visit column");
                meta.put("times",times);
                Files.write(tmp.resolve("times.txt"),times.stream().map(Object::toString).toList());
            }
            int[] count=new int[p];
            for (var row:t) {
                String id=field(row,"id");
                if (!keys.add(id) || id.matches("(?s).*[\\t\\r\\n].*")) throw new IOException("Use unique single-line subject IDs");
                int observed=0;
                for (int j=0;j<p;j++) {
                    String key=names.get(j+1), x=field(row,key);
                    if (j>0) w.write('\t');
                    if (!med && x.equals("NA")) {
                        w.write("NA");
                        missing++;
                    } else {
                        w.write(Double.toString(number(x,key)));
                        observed++;
                        count[j]++;
                    }
                }
                if (observed==0) throw new IOException("Every subject needs at least one observed visit");
                w.newLine();
            }
            if (keys.size()<3 || (med && keys.size()<=p+1) || Arrays.stream(count).min().orElse(0)<2)
                throw new IOException("Insufficient subjects or observed values per column");
            meta.put("columns",names);
        }
        meta.put("subjects",keys.size());
        meta.put("missing_measurements",missing);
        return List.copyOf(keys);
    }

    static void checkParameters(Path tmp, boolean med) throws IOException {
        Set<String> wanted=new HashSet<>(med?List.of("a","b","direct","indirect","total"):List.of("intercept","slope"));
        try (var t=open(tmp.resolve("results.tsv"),"term","estimate","se","z","p","lower","upper","standardized")) {
            for (var row:t) {
                if (!wanted.remove(field(row,"term"))) throw new IOException("Duplicate or unexpected effect");
                for (String key:t.getHeaderNames().subList(1,t.getHeaderNames().size())) number(field(row,key),key);
                double p=number(field(row,"p"),"P");
                if (p<0 || p>1 || number(field(row,"se"),"SE")<=0 ||
                        number(field(row,"lower"),"lower")>number(field(row,"upper"),"upper"))
                    throw new IOException("Invalid inference in R output");
            }
            if (!wanted.isEmpty()) throw new IOException("Missing effects "+wanted);
        }
        if (!med) try (var t=open(tmp.resolve("fit.tsv"),"loglik","bic","chisq","df")) {
            var results=t.getRecords();
            if (results.size()!=1) throw new IOException("Expected one fit");
            for (String key:t.getHeaderNames()) number(field(results.get(0),key),key);
        }
    }
}
