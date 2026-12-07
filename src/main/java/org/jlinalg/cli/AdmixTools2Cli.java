/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.Gson;
import java.io.*;
import java.nio.file.*;
import java.util.*;

final class AdmixTools2Cli {
    private AdmixTools2Cli() {}

    static final String HELP = """
        ADMIXTOOLS 2 human population genetics (original R package admixtools 2.0.0, tag v2.0.1)
        admixtools2 f2-original --geno-prefix PREFIX [--populations FILE --blgsize X --maxmiss X] --out NEW
        admixtools2 qpadm-original DATA --target POP --left SOURCES --right OUTGROUPS [--allsnps true|false] --out NEW
        admixtools2 qpwave-original DATA --left LEFT --right RIGHT [--allsnps true|false] --out NEW
        admixtools2 qpgraph-original DATA --graph FILE [--numstart N --return-fstats true|false] --out NEW
        admixtools2 find-graphs-original DATA [--populations FILE --init-graph FILE --outpop POP --numadmix N]
            [--max-admix N --admix-constraints TSV --replicates N --stop-gen N --stop-gen2 N --numgraphs N] --out NEW
        admixtools2 compare-graphs-original DATA --graph FILE --graph2 FILE --nboot N [--numstart N] --out NEW
        admixtools2 graph-constraints --graph EDGES.tsv [--admix-constraints TSV] --out NEW
            Native R-free maximum number of admixture events along paths to each leaf.
        DATA is one of --geno-prefix PREFIX, --f2-rds FILE, --f2-dir DIR.
        Population lists have one original identifier per line. Graphs accept headered from/to TSV, upstream
        qpGraph text or trusted local original graph RDS. Constraint columns are pop, min and max.
        All R operations accept --seed N, --rscript FILE, --r-library DIR and --timeout-seconds N.
        See docs/literature/admixtools2/ADAPTER.md for source-specific options and interpretation.
        """;

    static Set<String> options(String op) {
        var allowed = new HashSet<>(Set.of("geno-prefix","f2-rds","f2-dir","out","seed","rscript","r-library","timeout-seconds"));
        String extra = switch(op) {
            case "f2-original" -> "populations blgsize maxmiss minmaf maxmaf maxmem auto-only adjust-pseudohaploid afprod transitions transversions remove-na";
            case "qpadm-original" -> "left right target fudge fudge-twice boot constrained getcov return-f4 allsnps blgsize auto-only";
            case "qpwave-original" -> "left right fudge boot constrained allsnps blgsize auto-only";
            case "qpgraph-original" -> "graph numstart diag diag-f3 lsqmode allsnps constrained return-fstats f3basepop";
            case "find-graphs-original" -> "populations init-graph outpop numadmix max-admix admix-constraints replicates stop-gen stop-gen2 stop-score stop-sec numgraphs plusminus-generations reject-f4z opt-worst-residual";
            case "compare-graphs-original" -> "graph graph2 nboot numstart diag diag-f3 constrained lsqmode score-type";
            default -> throw new IllegalArgumentException("Unknown ADMIXTOOLS 2 operation " + op);
        };
        Collections.addAll(allowed,extra.split(" "));
        return allowed;
    }

    static void validate(String op, Map<String,String> o) {
        long count=List.of("geno-prefix","f2-rds","f2-dir").stream().filter(o::containsKey).count();
        if (count!=1) throw new IllegalArgumentException("Choose exactly one of --geno-prefix, --f2-rds and --f2-dir");
        if (op.equals("f2-original") && !o.containsKey("geno-prefix")) throw new IllegalArgumentException("f2-original requires --geno-prefix");
        if (op.startsWith("qpadm") || op.startsWith("qpwave")) {
            FollowupSupport.required(o,"left"); FollowupSupport.required(o,"right");
            if(op.startsWith("qpadm")) FollowupSupport.required(o,"target");
            if(!o.containsKey("geno-prefix") && (o.containsKey("blgsize") || o.containsKey("auto-only")))
                throw new IllegalArgumentException("--blgsize and --auto-only apply to original genotype input");
        }
        if(op.equals("qpgraph-original") || op.equals("compare-graphs-original")) FollowupSupport.required(o,"graph");
        if(op.equals("compare-graphs-original")) {
            FollowupSupport.required(o,"graph2"); FollowupSupport.required(o,"nboot");
            if(!Set.of("test","train").contains(o.getOrDefault("score-type","test")))
                throw new IllegalArgumentException("--score-type must be test or train");
        }
        for(String k:List.of("allsnps","getcov","return-f4","constrained","fudge-twice","auto-only","adjust-pseudohaploid",
                "afprod","transitions","transversions","remove-na","opt-worst-residual","return-fstats"))
            if(o.containsKey(k)) FollowupSupport.bool(o,k,false);
        if(FollowupSupport.bool(o,"allsnps",false) && !o.containsKey("geno-prefix"))
            throw new IllegalArgumentException("--allsnps true requires genotype input to compute quartet-specific SNP sets");
        if(o.containsKey("lsqmode") && !o.get("lsqmode").equals("2")) FollowupSupport.bool(o,"lsqmode",false);
        if(o.containsKey("boot") && !Set.of("true","false").contains(o.get("boot").toLowerCase(Locale.ROOT)))
            FollowupSupport.integer(o,"boot",0,1,Integer.MAX_VALUE);
        for(String k:List.of("timeout-seconds","numstart","numgraphs","replicates","stop-sec","nboot"))
            if(o.containsKey(k))FollowupSupport.integer(o,k,0,k.equals("nboot")?2:1,Integer.MAX_VALUE);
        for(String k:List.of("seed","numadmix","max-admix","stop-gen","stop-gen2","plusminus-generations"))
            if(o.containsKey(k)) FollowupSupport.integer(o,k,0,0,Integer.MAX_VALUE);
        if(o.containsKey("init-graph") && (o.containsKey("numadmix") || o.containsKey("outpop")))
            throw new IllegalArgumentException("With --init-graph the source infers admixtures and the outgroup from the starting graph");
        if(o.containsKey("max-admix") && o.containsKey("numadmix") && Integer.parseInt(o.get("max-admix"))<Integer.parseInt(o.get("numadmix")))
            throw new IllegalArgumentException("--max-admix must be at least --numadmix");
        for (String k:List.of("blgsize","maxmiss","minmaf","maxmaf","maxmem","fudge","diag","diag-f3","stop-score","reject-f4z")) {
            if(!o.containsKey(k))continue;
            double x=FollowupSupport.number(o,k,0);
            if(!Double.isFinite(x) || (!k.equals("stop-score") && x<0) || (Set.of("maxmem","blgsize").contains(k) && x<=0) ||
               (k.equals("maxmiss") && x>1) || (Set.of("minmaf","maxmaf").contains(k) && x>0.5))
                throw new IllegalArgumentException("Invalid source parameter --"+k);
        }
        if(FollowupSupport.number(o,"minmaf",0)>FollowupSupport.number(o,"maxmaf",0.5))
            throw new IllegalArgumentException("--minmaf exceeds --maxmaf");
    }

    static int run(String[] args, PrintStream out, PrintStream err) {
        if(args.length==0 || args.length==1 && Set.of("help","--help","-h").contains(args[0])) {out.print(HELP);return 0;}
        if(args[0].equals("graph-constraints")) return AdmixTools2GraphCheck.run(args,out,err);
        try {
            String op=args[0];
            var opts=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),options(op));
            int[] code={0};
            FollowupSupport.externalTransaction(opts,"admixtools2-"+op,(stage,manifest)->{
                var warnings=new LinkedHashSet<String>();
                var promoted=new ArrayList<Path>();
                Path products=Files.createDirectory(stage.resolve("products"));
                try {
                    validate(op,opts);
                    var params=AdmixTools2Inputs.resolve(opts);
                    var inputs=AdmixTools2Inputs.hashes(params,stage);
                    manifest.put("scientific_inputs",inputs);
                    var result=AdmixTools2Original.run(op,opts,params,stage,products);
                    if(!inputs.equals(AdmixTools2Inputs.hashes(params,stage))) throw new IOException("Inputs changed during original analysis");
                    manifest.put("analysis",result);
                    if(result.get("warnings") instanceof List<?> msgs)msgs.forEach(m->warnings.add(m.toString()));
                    try(var files=Files.list(products)) {
                        for(Path file:files.toList())promoted.add(Files.move(file,stage.resolve(file.getFileName())));
                    }
                } catch(NoSuchFileException missing) {
                    code[0]=3;warnings.add("SKIP3. "+missing.getMessage()+". Restore the exact runtime or indicated local input and retry. See docs/literature/admixtools2/ADAPTER.md.");
                } catch(Exception failure) {
                    code[0]=2;warnings.add("FAIL2. "+failure.getMessage()+". Review the study design and runtime.log, then retry in a new output directory.");
                } finally {
                    if(code[0]!=0) {for(Path file:promoted)Files.deleteIfExists(file); Files.deleteIfExists(stage.resolve("original-result.json"));}
                    FollowupSupport.removeTree(products);
                }
                String status=code[0]==3?"skipped":code[0]==2?"failed":warnings.isEmpty()?"completed":"completed-with-warnings";
                manifest.put("analysis_status",status);
                Files.writeString(stage.resolve("analysis-status.json"),new Gson().toJson(Map.of("status",status,"exit_code",code[0]))+"\n");
                if(!warnings.isEmpty())Files.writeString(stage.resolve("WARNINGS.md"),"# ADMIXTOOLS 2 "+status+"\n\n"+String.join("\n\n",warnings)+"\n");
            });
            Path dest=Path.of(opts.get("out"));if(Files.isRegularFile(dest.resolve("WARNINGS.md")))err.print(Files.readString(dest.resolve("WARNINGS.md")));
            if(code[0]==0)out.println("Wrote upstream ADMIXTOOLS 2 results to "+dest);
            return code[0];
        } catch(Exception e){err.println("FAIL2. "+e.getMessage()+". See admixtools2 --help.");return 2;}
    }
}
