/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;

/** Observational ligand activity and link tables from a separately installed nichenetr package. */
final class NichenetOriginal {
    static final String HELP="""
        nichenet original --model RDS|TSV[.gz] --geneset LIST --background LIST --ligands LIST --out NEW
          [--receptors LIST --lr-network RDS|TSV[.gz] --weighted-lr RDS|TSV[.gz]]
          [--rank-by aupr_corrected|pearson|auroc|aupr --top-ligands N --top-targets 250]
          [--r-library DIR --rscript FILE --release 2.2.0 --timeout-seconds 86400]
        Supply one gene symbol per line. Matrix rows are target genes, columns are candidate ligands.
        A wide TSV starts with target, gene, or a blank column name. Receptor tables require from,
        to, and weight for the weighted table. A complete weighted-network RDS can supply lr_sig.
        Outputs include activities.tsv, target-links.tsv, optional receptor-links.tsv and original.rds.
        Review WARNINGS.md for missing model genes, undefined metrics and empty link results.
        """;
    private static final Set<String> OPTIONS=Set.of("model","geneset","background","ligands","out","receptors","lr-network","weighted-lr",
        "rank-by","top-ligands","top-targets","r-library","rscript","release","timeout-seconds");
    private NichenetOriginal() {}
    static int run(String[] args,PrintStream out,PrintStream err) {
        if(args.length==1 && args[0].equals("--help")) {out.print(HELP);return 0;}
        try {
            var o=FollowupSupport.options(args,OPTIONS);
            return VariantScoreAnalysis.execute("NicheNet","original",o,out,err,(work,manifest,warnings)->fit(o,work,manifest,warnings));
        } catch(IllegalArgumentException e) {err.println("FAIL2. "+e.getMessage()+". See nichenet original --help.");return 2;}
    }
    private static void fit(Map<String,String> o,Path work,Map<String,Object> manifest,List<String> warnings) throws Exception {
        String release=o.getOrDefault("release","2.2.0");
        if (!release.equals("2.2.0")) throw new IOException("Use the qualified --release 2.2.0");
        String rank=o.getOrDefault("rank-by","aupr_corrected");
        if(!Set.of("aupr_corrected","aupr","auroc","pearson").contains(rank)) throw new IOException("Choose aupr_corrected, aupr, auroc, or pearson for --rank-by");
        int targets=FollowupSupport.integer(o,"top-targets",250,1,Integer.MAX_VALUE);
        int top=o.containsKey("top-ligands")?FollowupSupport.integer(o,"top-ligands",1,1,Integer.MAX_VALUE):0;
        int timeout=FollowupSupport.integer(o,"timeout-seconds",86400,1,Integer.MAX_VALUE);
        List<String> receptorInputs=List.of("receptors","lr-network","weighted-lr");
        long n=receptorInputs.stream().filter(o::containsKey).count();
        if(n!=0 && n!=3)throw new IOException("Provide --receptors, --lr-network and --weighted-lr together to calculate receptor links");
        Path lib=o.containsKey("r-library")?Path.of(o.get("r-library")).toAbsolutePath().normalize():
            Path.of(System.getProperty("user.home"),".local","opt","omicsmatic","nichenet",release,"R-library");
        if(o.containsKey("r-library") && !Files.isDirectory(lib)) throw new VariantScoreAnalysis.Unavailable("Restore the nichenetr R library and specify its directory with --r-library");
        String exe=o.getOrDefault("rscript","Rscript");
        if(o.containsKey("rscript")){
            var path=Path.of(exe).toAbsolutePath().normalize();
            if(!Files.isRegularFile(path)||!Files.isExecutable(path)) throw new VariantScoreAnalysis.Unavailable("Install R and provide its Rscript executable with --rscript FILE");
            exe=path.toString();
        }
        Path script=work.resolve("run.R");
        var cmd=new ArrayList<>(List.of(exe,"--vanilla",script.toString(),work.toString(),lib.toString(),rank,Integer.toString(top),Integer.toString(targets)));
        for(String key:List.of("model","geneset","background","ligands","receptors","lr-network","weighted-lr")){
            if(n==0 && receptorInputs.contains(key)) continue;
            Path path=Path.of(FollowupSupport.required(o,key)).toAbsolutePath().normalize();
            if(!Files.isRegularFile(path)) throw new NoSuchFileException("Restore --"+key+" or specify its existing file");
            if(Files.size(path)==0) throw new IOException("Empty --"+key+". Supply the measured gene list or model input");
            manifest.put(key+"_sha256",FollowupSupport.hash(path));cmd.add(path.toRealPath().toString());
        }
        manifest.put("release",release);manifest.put("rank_by",rank);manifest.put("top_targets",targets);
        manifest.put("top_ligands",top==0?"all":Integer.toString(top));
        try(var in=NichenetOriginal.class.getResourceAsStream("/org/jlinalg/nichenet/run.R")){
            if(in==null)throw new IOException("Restore the full OmicsMatic JAR with the NicheNet worker");
            Files.copy(in,script);
        }
        var b=new ProcessBuilder(cmd).redirectErrorStream(true).redirectOutput(work.getParent().resolve("caller.log").toFile());
        for(String key:List.of("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS")) b.environment().put(key,"1");
        Process proc;
        try{proc=b.start();}catch(IOException e){throw new VariantScoreAnalysis.Unavailable("Install R and the qualified nichenetr package, then point --rscript to its executable");}
        try{if(!proc.waitFor(timeout,TimeUnit.SECONDS)) throw new IOException("Original NicheNet exceeded --timeout-seconds; increase the time limit and inspect caller.log");}
        finally{
            if(proc.isAlive()){
                var tree=OwnedProcesses.descendants(proc).toList();tree.forEach(ProcessHandle::destroyForcibly);
                proc.destroyForcibly().waitFor();for(var p:tree)if(p.isAlive())p.onExit().get(10,TimeUnit.SECONDS);
            }
            Files.deleteIfExists(script);
        }
        Path notes=work.resolve("warnings.txt");
        if(Files.isRegularFile(notes))for(String note:Files.readAllLines(notes))if(!note.isBlank())warnings.add("WARNING. "+note);
        if(proc.exitValue()!=0){
            Path why=work.resolve("diagnosis.txt");
            String message=Files.isRegularFile(why)?Files.readString(why).strip():"Original NicheNet failed. Inspect caller.log";
            if(proc.exitValue()==3)throw new VariantScoreAnalysis.Unavailable(message);
            throw new IOException(message);
        }
        var products=new ArrayList<>(List.of("activities.tsv","target-links.tsv","original.rds","runtime.tsv"));
        if(n>0)products.add("receptor-links.tsv");
        for(String name:products)if(!Files.isRegularFile(work.resolve(name))||Files.size(work.resolve(name))==0)throw new IOException("Missing original "+name+". Inspect caller.log");
        Files.deleteIfExists(notes);
    }
}
