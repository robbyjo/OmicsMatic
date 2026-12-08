/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;

/** Runs the separately installed, verified riboWaltz release on transcript-coordinate footprints. */
final class RibowaltzOriginal {
    static final String HELP="""
        ribowaltz original (--reads TSV[.gz] | --bams MANIFEST.tsv)
          (--annotation TSV[.gz] | --gtf FILE) --out NEW
          [--length-filter none|periodicity|custom --periodicity-threshold 50 --min-length N --max-length N]
          [--flanking 6 --extremity auto|5end|3end --start true|false --indel-threshold 5]
          [--rscript FILE --r-library DIR --release 2.0 --timeout-seconds 86400]
        Read columns: sample, transcript, end5, end3, length, cds_start, cds_stop (1-based inclusive).
        Annotation: transcript, l_utr5, l_cds, l_utr3. Manifest: sample, bam (relative to manifest).
        BAMs must use transcript coordinates. The original caller filters negative-strand alignments.
        Results: offsets.tsv, sites.tsv, frames.tsv, region-frames.tsv, runtime.tsv and original.rds.
        """;
    private static final Set<String> OPTIONS=Set.of("reads","bams","annotation","gtf","out","length-filter",
        "periodicity-threshold","min-length","max-length","flanking","extremity","start","indel-threshold",
        "rscript","r-library","release","timeout-seconds");

    static int run(String[] args,PrintStream out,PrintStream err) {
        if(args.length==1 && args[0].equals("--help")) {out.print(HELP);return 0;}
        try {
            var o=FollowupSupport.options(args,OPTIONS);
            return VariantScoreAnalysis.execute("riboWaltz","original",o,out,err,(work,manifest,warnings)->fit(o,work,manifest,warnings));
        } catch(IllegalArgumentException ex) {err.println("FAIL2. "+ex.getMessage()+". See ribowaltz original --help.");return 2;}
    }
    private static String one(Map<String,String> o,String a,String b) throws IOException {
        if(o.containsKey(a)==o.containsKey(b)) throw new IOException("Provide exactly one of --"+a+" and --"+b);
        return o.containsKey(a)?a:b;
    }
    private static void fit(Map<String,String> o,Path work,Map<String,Object> manifest,List<String> warnings) throws Exception {
        if(!"2.0".equals(o.getOrDefault("release","2.0")))throw new IOException("Select the qualified riboWaltz --release 2.0");
        String input=one(o,"reads","bams"),annotation=one(o,"annotation","gtf");
        String filter=o.getOrDefault("length-filter","none"),end=o.getOrDefault("extremity","auto"),start=o.getOrDefault("start","true");
        if(!Set.of("none","periodicity","custom").contains(filter))throw new IOException("Choose none, periodicity or custom for --length-filter");
        if(!Set.of("auto","5end","3end").contains(end))throw new IOException("Choose auto, 5end or 3end for --extremity");
        if(!Set.of("true","false").contains(start))throw new IOException("--start accepts true or false");
        if(filter.equals("custom")) {
            if(!o.containsKey("min-length")||!o.containsKey("max-length"))throw new IOException("A custom length filter needs --min-length and --max-length");
        } else if(o.containsKey("min-length")||o.containsKey("max-length"))throw new IOException("Use --length-filter custom with --min-length and --max-length");
        int min=FollowupSupport.integer(o,"min-length",1,1,Integer.MAX_VALUE),max=FollowupSupport.integer(o,"max-length",min,min,Integer.MAX_VALUE);
        int pct=FollowupSupport.integer(o,"periodicity-threshold",50,10,100);
        if(o.containsKey("periodicity-threshold")&&!filter.equals("periodicity"))throw new IOException("--periodicity-threshold requires --length-filter periodicity");
        int flank=FollowupSupport.integer(o,"flanking",6,0,Integer.MAX_VALUE),indel=FollowupSupport.integer(o,"indel-threshold",5,0,Integer.MAX_VALUE);
        int timeout=FollowupSupport.integer(o,"timeout-seconds",86400,1,Integer.MAX_VALUE);
        Path lib=o.containsKey("r-library")?Path.of(o.get("r-library")).toAbsolutePath().normalize():
            Path.of(System.getProperty("user.home"),".local","opt","omicsmatic","ribowaltz","2.0","R-library");
        if(o.containsKey("r-library")&&!Files.isDirectory(lib))throw new VariantScoreAnalysis.Unavailable("Restore riboWaltz 2.0 and supply its --r-library");
        String rscript=o.getOrDefault("rscript","Rscript");
        if(o.containsKey("rscript")){
            Path r=Path.of(rscript).toAbsolutePath().normalize();if(!Files.isRegularFile(r)||!Files.isExecutable(r))
                throw new VariantScoreAnalysis.Unavailable("Install R and supply an executable --rscript FILE");
            rscript=r.toString();
        }
        Path script=work.resolve("run.R");
        try(var res=RibowaltzOriginal.class.getResourceAsStream("/org/jlinalg/ribowaltz/run.R")){
            if(res==null)throw new IOException("Restore the complete OmicsMatic JAR with the original R worker");
            Files.copy(res,script);
        }
        List<String> cmd=new ArrayList<>(List.of(rscript,"--vanilla",script.toString(),work.toString(),lib.toString(),input));
        for(String key:List.of(input,annotation)){
            Path p=Path.of(o.get(key)).toAbsolutePath().normalize();
            if(!Files.isRegularFile(p))throw new VariantScoreAnalysis.Unavailable("Restore --"+key+" and retry with a new output directory");
            if(Files.size(p)==0)throw new IOException("Empty --"+key+" file. Supply a nonempty table or annotation");
            cmd.add(p.toString());manifest.put(key+"_sha256",FollowupSupport.hash(p));
        }
        cmd.addAll(List.of(annotation,filter,Integer.toString(pct),Integer.toString(min),Integer.toString(max),Integer.toString(flank),end,start,Integer.toString(indel)));
        manifest.put("release","2.0");manifest.put("length_filter",filter);manifest.put("extremity",end);
        manifest.put("flanking",flank);manifest.put("start",start);manifest.put("indel_threshold",indel);
        if(filter.equals("periodicity"))manifest.put("periodicity_threshold",pct);
        if(filter.equals("custom"))manifest.put("length_range",List.of(min,max));
        var builder=new ProcessBuilder(cmd).redirectErrorStream(true).redirectOutput(work.getParent().resolve("caller.log").toFile());
        for(String n:List.of("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS"))builder.environment().put(n,"1");
        Process proc;
        try{proc=builder.start();}catch(IOException e){throw new VariantScoreAnalysis.Unavailable("Install R and provide --rscript FILE");}
        try{if(!proc.waitFor(timeout,TimeUnit.SECONDS))throw new IOException("riboWaltz exceeded --timeout-seconds. Inspect caller.log and set a longer limit");}
        finally{if(proc.isAlive()){var tree=OwnedProcesses.descendants(proc).toList();tree.forEach(ProcessHandle::destroyForcibly);proc.destroyForcibly().waitFor();for(var child:tree)if(child.isAlive())child.onExit().get(10,TimeUnit.SECONDS);}
            Files.deleteIfExists(script);}
        Path notes=work.resolve("warnings.txt");
        if(Files.isRegularFile(notes))for(String n:Files.readAllLines(notes))if(!n.isBlank())warnings.add("WARNING. "+n);
        if(proc.exitValue()!=0){
            Path detail=work.resolve("diagnosis.txt");String why=Files.isRegularFile(detail)?Files.readString(detail).strip():"Original caller failed. Inspect caller.log.";
            if(proc.exitValue()==3)throw new VariantScoreAnalysis.Unavailable(why);throw new IOException(why);
        }
        for(String n:List.of("offsets.tsv","sites.tsv","frames.tsv","region-frames.tsv","runtime.tsv","original.rds")){
            Path p=work.resolve(n);if(!Files.isRegularFile(p)||Files.size(p)==0)throw new IOException("Missing "+n+" from the original caller. Inspect caller.log");
        }
        Files.deleteIfExists(notes);
    }
    private RibowaltzOriginal(){}
}
