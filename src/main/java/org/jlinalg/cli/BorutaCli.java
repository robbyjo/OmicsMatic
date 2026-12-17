/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import com.google.gson.Gson;
import static org.jlinalg.cli.AnalysisFileSupport.*;

/** Feature selection on prepared tables, separate from downstream performance estimation. */
final class BorutaCli {
    private BorutaCli() {}
    private static final String HELP="""
            boruta r --input TRAIN --task regression|classification --out NEW
              [--features LIST] [--missing fail|omit] [--rough true|false] [--max-runs 100]
              [--seed 42] [--rscript Rscript] [--timeout 1800]
              Requires R with Boruta and ranger. Review original and final decisions.
            boruta python --input TRAIN --positive LABEL --out NEW
              [--memberships TSV | --cases half|all --repeats 9] [--preserve LIST]
              [--include-rank-two false|true] [--max-iter 100] [--seed 42]
              [--python python] [--timeout 1800]
              Requires BorutaPy, scikit-learn, NumPy and SciPy. Prefer externally
              matched iteration,id rows. Random sampling does not enforce matching.
            TRAIN is TSV with id, response and numeric predictors. LIST is a one-column
              TSV with header feature. Keep confirmation separate from forced retention.
            boruta summarize --input DECISIONS --out NEW
              Java summary of group, feature, platform, median, decision in TSV.
            SKIP3 means restore missing data or install dependencies if permitted.
            FAIL2 means check inputs, settings and fit diagnostics before a fresh run.
            Read WARNINGS.md and docs/literature/boruta.md.
            """;
    private static final String SOURCE_HASH="4cd214d02b366aea53cc0cc8e844db0d518bb050616395eabccec41381e47f0b";

    static int run(String[] args,PrintStream out,PrintStream err) {
        if (args.length==0 || args[0].equals("help") || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            String mode=args[0];
            var keys=switch(mode) {
                case "r" -> Set.of("input","out","task","features","missing","rough","max-runs","seed","rscript","timeout");
                case "python" -> Set.of("input","out","positive","memberships","cases","repeats","preserve",
                        "include-rank-two","max-iter","seed","python","timeout");
                case "summarize" -> Set.of("input","out");
                default -> throw new IllegalArgumentException("Choose r, python or summarize");
            };
            var opts=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),keys);
            return VariantScoreAnalysis.execute("boruta",mode,opts,out,err,(dir,meta,warnings)->{
                Map<String,Pin> pins=new LinkedHashMap<>();
                for (String key:List.of("input","features","preserve","memberships")) {
                    if (!key.equals("input") && !opts.containsKey(key)) continue;
                    Pin p=input(opts,key);
                    pins.put(key,p);
                    meta.put(key+"_sha256",p.sha256());
                }
                Path train=pins.get("input").path();
                if (mode.equals("summarize")) BorutaSummary.accept(train,dir,warnings);
                else fit(mode,train,dir,pins,opts,meta,warnings);
                for (Pin p:pins.values()) p.check();
            });
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. "+e.getMessage()+". See boruta --help.");
            return 2;
        }
    }

    private static String choice(Map<String,String> opts,String key,String... allowed) throws IOException {
        String s=opts.getOrDefault(key,allowed[0]);
        if (!List.of(allowed).contains(s)) throw new IOException("Choose --"+key+" from "+String.join(", ",allowed));
        return s;
    }

    record Fit(int forestSeed,int selectorSeed,int[] rows) {}
    record Plan(String positive,int maxIter,List<Fit> fits) {}

    static Plan plan(ForestTable.Data data,Map<String,String> opts,Path memberships,int seed,
                     List<String> warnings) throws IOException {
        int label=data.levels().indexOf(opts.getOrDefault("positive",""));
        if (data.levels().size()!=2 || label<0)
            throw new IOException("Supply two classes and specify the observed --positive label");
        int[] y=data.responses().stream().mapToInt(v->v.equals(opts.get("positive"))?1:0).toArray();
        List<int[]> samples;
        if (memberships!=null) {
            if (opts.containsKey("cases") || opts.containsKey("repeats"))
                throw new IOException("Memberships already specify the selected cases and repeat count");
            samples=BorutaPlan.supplied(memberships,data.ids(),y);
            warnings.add("Check the supplied matching criteria independently. Membership checks cover counts and identities only.");
        } else {
            int repeats=FollowupSupport.integer(opts,"repeats",9,1,100);
            boolean all=choice(opts,"cases","half","all").equals("all");
            samples=BorutaPlan.sample(y,repeats,seed,all);
            warnings.add("UNMATCHED SAMPLING. Supply --memberships to reproduce matched control sets.");
            if (all) warnings.add("All positives entered selection. Evaluate performance on separate observations.");
        }
        var rng=new SplittableRandom(seed).split();
        var fits=new ArrayList<Fit>();
        for (int[] rows:samples)
            fits.add(new Fit(rng.nextInt(Integer.MAX_VALUE),rng.nextInt(Integer.MAX_VALUE),rows));
        return new Plan("C"+(label+1),FollowupSupport.integer(opts,"max-iter",100,11,10000),fits);
    }

    private static void writePlan(Plan plan,ForestTable.Data data,Path temp,Path dir) throws IOException {
        var seen=new BitSet();
        try (var output=Files.newBufferedWriter(temp.resolve("plan.json"));
             var seeds=VariantScoreAnalysis.output(dir,"seeds.tsv","iteration","forest","selector");
             var members=VariantScoreAnalysis.output(dir,"memberships.tsv","iteration","id");
             var unused=VariantScoreAnalysis.output(dir,"unused.tsv","id","response")) {
            new Gson().toJson(plan,output);
            int i=0;
            for (var fit:plan.fits()) {
                seeds.printRecord(++i,fit.forestSeed(),fit.selectorSeed());
                for (int j:fit.rows()) {
                    members.printRecord(i,data.ids().get(j));
                    seen.set(j);
                }
            }
            for (int j=0;j<data.ids().size();j++)
                if (!seen.get(j)) unused.printRecord(data.ids().get(j),data.responses().get(j));
        }
    }

    private static void fit(String mode,Path train,Path dir,Map<String,Pin> pins,Map<String,String> opts,
                            Map<String,Object> meta,List<String> warnings) throws Exception {
        boolean r=mode.equals("r");
        if (r) FollowupSupport.required(opts,"task");
        boolean classification=!r || choice(opts,"task","regression","classification").equals("classification");
        int seed=FollowupSupport.integer(opts,"seed",42,0,Integer.MAX_VALUE);
        boolean omit=choice(opts,"missing","fail","omit").equals("omit");
        boolean rough=choice(opts,"rough","true","false").equals("true");
        boolean rankTwo=choice(opts,"include-rank-two","false","true").equals("true");
        int runs=FollowupSupport.integer(opts,"max-runs",100,11,10000);
        int timeout=FollowupSupport.integer(opts,"timeout",1800,1,Integer.MAX_VALUE);
        Path temp=Files.createDirectory(dir.resolve("run"));
        Path columns=pins.containsKey("features")?pins.get("features").path():null;
        var data=BorutaTable.prepare(train,columns,temp,dir,classification,omit,warnings);
        if (data.features().size()<2) throw new IOException("Supply at least two predictors");
        Set<String> preserved=pins.containsKey("preserve")
                ?new LinkedHashSet<>(BorutaTable.names(pins.get("preserve").path())):Set.of();
        if (!data.features().containsAll(preserved) || preserved.size()==data.features().size())
            throw new IOException("Specify only observed preserved columns and leave at least one candidate");
        try (var key=VariantScoreAnalysis.output(dir,"columns.tsv","alias","feature")) {
            int n=0;
            for (String name:data.features()) key.printRecord("X"+(++n),name);
        }
        meta.put("seed",seed);
        meta.put("rows",data.ids().size());
        meta.put("features",data.features().size());
        String executable=r?opts.getOrDefault("rscript","Rscript"):opts.getOrDefault("python","python");
        if (executable.contains("/") || executable.contains("\\"))
            executable=Path.of(executable).toAbsolutePath().toString();
        String script=r?"fit.R":"fit.py";
        try (var resource=BorutaCli.class.getResourceAsStream("/org/jlinalg/boruta/"+script)) {
            if (resource==null) throw new IOException("Restore the JAR with the Boruta workers");
            Files.copy(resource,temp.resolve(script));
        }
        List<String> command;
        int iterations=0;
        if (r) {
            command=List.of(executable,"--vanilla",script,opts.get("task"),Integer.toString(seed),
                    Integer.toString(runs),Boolean.toString(rough),Integer.toString(data.features().size()));
            meta.put("task",opts.get("task"));
            meta.put("rough_fix",rough);
            meta.put("max_runs",runs);
        } else {
            Path membership=pins.containsKey("memberships")?pins.get("memberships").path():null;
            Plan plan=plan(data,opts,membership,seed,warnings);
            writePlan(plan,data,temp,dir);
            iterations=plan.fits().size();
            meta.put("iterations",iterations);
            meta.put("max_iter",plan.maxIter());
            meta.put("include_rank_two",rankTwo);
            meta.put("positive_alias",plan.positive());
            command=List.of(executable,"-I","-B",script);
        }
        var hashes=new LinkedHashMap<String,String>();
        for (String file:List.of("train.tsv",script,"plan.json"))
            if (Files.exists(temp.resolve(file))) hashes.put(file,FollowupSupport.hash(temp.resolve(file)));
        meta.put("worker_inputs",hashes);
        Path log=temp.resolve("worker.log");
        int code=process(command,log,temp,timeout);
        String detail=diagnostic(log);
        if (code==3) throw new VariantScoreAnalysis.Unavailable(detail);
        if (code!=0) throw new IOException("Boruta exited "+code+". "+detail);
        if (!detail.isBlank()) warnings.add("Review dependency and fit messages. "+detail);
        try {
            for (var e:hashes.entrySet())
                if (!FollowupSupport.hash(temp.resolve(e.getKey())).equals(e.getValue()))
                    throw new IOException("Staged inputs changed during selection");
            versions(temp,dir,r,warnings);
            if (r) BorutaHistory.accept(temp,dir,data.features(),runs,rough,warnings);
            else BorutaUnion.accept(temp,dir,data.features(),iterations,rankTwo,preserved,warnings);
        } catch (NoSuchFileException e) {
            throw new IOException("Missing Boruta output. Check the selected executable and package versions",e);
        }
        FollowupSupport.removeTree(temp);
    }

    static void versions(Path temp,Path dir,boolean r,List<String> warnings) throws IOException {
        var lines=Files.readAllLines(temp.resolve("versions.txt"));
        if (lines.size()!=1) throw new IOException("Expected one Boruta version record");
        String text=lines.get(0);
        String[] fields=text.split("\t",-1);
        if (fields.length!=(r?3:6)) throw new IOException("Unexpected version count");
        for (int j=0;j<(r?3:5);j++)
            if (!fields[j].matches("[0-9][a-zA-Z0-9.+_-]*")) throw new IOException("Invalid version record");
        if (!r && !fields[5].matches("[0-9a-f]{64}")) throw new IOException("Invalid BorutaPy digest");
        String header=r?"R\tBoruta\tranger":"python\tBoruta\tsklearn\tnumpy\tscipy\tboruta_py_sha256";
        if (!text.equals(r?"4.6.1\t9.0.0\t0.18.0":"3.10.13\t0.4.3\t1.3.0\t1.22.4\t1.11.4\t"+SOURCE_HASH))
            warnings.add("Runtime differs from the tested configuration. Compare versions.tsv and the documented pins.");
        Files.writeString(dir.resolve("versions.tsv"),header+"\n"+text+"\n");
    }
}
