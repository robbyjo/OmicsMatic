/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.Gson;
import com.google.gson.JsonObject;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;

/** Invokes HapNe's published, version-checked histogram or demographic inference procedure. */
final class HapNeOriginal {
    private HapNeOriginal() {}
    private static final Gson JSON=new Gson();
    static final String HELP="""
            hapne-ibd original --histograms DIR --sample-size N --out NEW
                [--build grch37|grch38 --mode regularised|fixed --bootstraps 100 --seed N]
                [--u-min MORGAN --u-max MORGAN --t-max GENERATIONS --yearly-rate-growth RATE]
                [--sigma2 NUMBER --nb-parameters N --filter-regions true|false --bootstrap-time-update true|false]
            hapne-ibd original-hist --segments DIR --out NEW
                [--build grch37|grch38 --cm-column 8 --missing-regions fail|empty]
            Both original operations accept --python FILE and --timeout-seconds N.
            Inference expects all 39 *.ibd.hist arm files and a diploid participant count.
            Original histogram inputs are per-arm, tab-delimited *.ibd.gz shards.
            """;

    static int run(String op,String[] args,PrintStream out,PrintStream err) {
        boolean hist=op.equals("original-hist");
        try {
            if(!hist && !op.equals("original"))throw new IllegalArgumentException("Unknown original HapNe operation "+op);
            var allowed=new HashSet<>(Set.of("out","python","build","timeout-seconds"));
            allowed.addAll(hist?Set.of("segments","cm-column","missing-regions"):
                    Set.of("histograms","sample-size","mode","bootstraps","seed","u-min","u-max","t-max","yearly-rate-growth","sigma2","nb-parameters","filter-regions","bootstrap-time-update"));
            Map<String,String> opts=FollowupSupport.options(args,allowed);
            int[] code={0};
            FollowupSupport.externalTransaction(opts,"hapne-ibd-"+op,(dir,manifest)->{
                Path raw=Files.createDirectory(dir.resolve("original"));
                var warnings=new LinkedHashSet<String>();
                try {
                    var request=request(hist,opts);
                    String bin=opts.getOrDefault("python",System.getenv().getOrDefault("HAPNE_PYTHON",
                            Path.of(System.getProperty("user.home"),".local","opt","omicsmatic","hapne","1.20240807","bin","python").toString()));
                    int timeout=FollowupSupport.integer(opts,"timeout-seconds",86400,1,Integer.MAX_VALUE);
                    code[0]=execute(raw,FollowupSupport.executable(bin),request,timeout,warnings);
                    manifest.put("source_commit","1c0d794ff6b733823a5cfce49ebdac039a0534a1");
                    manifest.put("parameter_values",request);
                    if(code[0]==0) {
                        try(Reader reader=Files.newBufferedReader(raw.resolve("qualification.json"))) {
                            var report=JSON.fromJson(reader,JsonObject.class);
                            if(report==null || report.get("region_count").getAsInt()!=39)throw new IOException("Invalid original HapNe qualification manifest");
                            manifest.put("source_release",report.get("version").getAsString());
                        }
                    }
                } catch(NoSuchFileException e) {
                    code[0]=3;warnings.add("SKIP3. "+e.getMessage()+". Restore the input or select the HapNe 1.20240807 interpreter using --python and rerun.");
                } catch(Exception e) {
                    if(e instanceof InterruptedException)Thread.currentThread().interrupt();
                    code[0]=2;warnings.add("FAIL2. "+e.getMessage()+". Check the settings and diagnostics/external.log, then rerun into a new output directory.");
                }
                if(code[0]!=0)Files.move(raw,dir.resolve("diagnostics"));
                String state=code[0]==2?"failed":code[0]==3?"skipped":warnings.isEmpty()?"completed":"completed-with-warnings";
                manifest.put("analysis_status",state);manifest.put("warnings",warnings);
                Files.writeString(dir.resolve("analysis-status.json"),JSON.toJson(Map.of("status",state,"exit_code",code[0]))+"\n");
                if(!warnings.isEmpty())Files.writeString(dir.resolve("WARNINGS.md"),String.join("\n\n",warnings)+"\n");
            });
            Path dest=Path.of(opts.get("out"));
            if(Files.exists(dest.resolve("WARNINGS.md")))err.print(Files.readString(dest.resolve("WARNINGS.md")));
            if(code[0]==0)out.println("Wrote original HapNe output to "+dest);
            return code[0];
        } catch(Exception e){err.println("FAIL2. "+e.getMessage()+". See hapne-ibd --help.");return 2;}
    }

    static Map<String,Object> request(boolean hist,Map<String,String> o) throws IOException {
        var values=new LinkedHashMap<String,Object>();
        values.put("operation",hist?"original-hist":"original");
        String build=o.getOrDefault("build","grch37").toLowerCase(Locale.ROOT);
        if(!Set.of("grch37","grch38").contains(build))throw new IllegalArgumentException("--build must be grch37 or grch38");
        values.put("genome_build",build);
        Path input=Path.of(FollowupSupport.required(o,hist?"segments":"histograms")).toAbsolutePath().normalize();
        if(!Files.isDirectory(input))throw new NoSuchFileException("Missing input directory "+input);
        values.put("input",input.toString());
        if(hist) {
            values.put("cm_column",FollowupSupport.integer(o,"cm-column",8,1,Integer.MAX_VALUE));
            String missing=o.getOrDefault("missing-regions","fail");
            if(!Set.of("empty","fail").contains(missing))throw new IllegalArgumentException("--missing-regions must be fail or empty");
            values.put("missing_regions",missing);
            return values;
        }
        FollowupSupport.required(o,"sample-size");
        values.put("nb_samples",FollowupSupport.integer(o,"sample-size",0,1,Integer.MAX_VALUE));
        values.put("nb_bootstraps",FollowupSupport.integer(o,"bootstraps",100,1,Integer.MAX_VALUE));
        String mode=o.getOrDefault("mode","regularised");
        if(!Set.of("regularised","fixed").contains(mode))throw new IllegalArgumentException("--mode must be fixed or regularised");
        values.put("mode",mode);
        if(o.containsKey("seed"))values.put("seed",FollowupSupport.integer(o,"seed",0,0,Integer.MAX_VALUE));
        if(o.containsKey("nb-parameters"))values.put("nb_parameters",FollowupSupport.integer(o,"nb-parameters",0,2,Integer.MAX_VALUE));
        if(o.containsKey("t-max"))values.put("t_max",FollowupSupport.integer(o,"t-max",125,26,Integer.MAX_VALUE));
        for(String k:List.of("filter-regions","bootstrap-time-update"))
            if(o.containsKey(k))values.put(k.replace('-','_'),FollowupSupport.bool(o,k,true));
        for(String k:List.of("yearly-rate-growth","sigma2","u-min","u-max")) {
            if(!o.containsKey(k))continue;
            double v=FollowupSupport.number(o,k,Double.NaN);
            if(!Double.isFinite(v)||v<=0)throw new IllegalArgumentException("--"+k+" must be finite and positive");
            values.put(k.replace('-','_'),v);
        }
        double lo=(double)values.getOrDefault("u_min",0.02),hi=(double)values.getOrDefault("u_max",0.5);
        if(hi<=lo)throw new IllegalArgumentException("--u-max must exceed --u-min (both in Morgans)");
        return values;
    }

    private static int execute(Path raw,String bin,Map<String,Object> options,int timeout,Set<String> warnings) throws Exception {
        Path worker=raw.resolve("worker.py"),params=raw.resolve("parameters.json"),log=raw.resolve("external.log");
        try(InputStream in=HapNeOriginal.class.getResourceAsStream("/org/jlinalg/cli/hapne-original.py")){
            if(in==null)throw new IOException("Missing HapNe runner resource");Files.copy(in,worker);
        }
        Files.writeString(params,JSON.toJson(options)+"\n");
        var b=new ProcessBuilder(bin,"-B",worker.toAbsolutePath().toString(),params.toAbsolutePath().toString()).directory(raw.toFile())
                .redirectErrorStream(true).redirectOutput(log.toFile());
        for(String k:List.of("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMBA_NUM_THREADS"))b.environment().put(k,"1");
        b.environment().put("MPLBACKEND","Agg");
        int result;
        try {
            Process p;
            try{p=b.start();}catch(IOException e){throw new NoSuchFileException("Could not start interpreter "+bin);}
            try{if(!p.waitFor(timeout,TimeUnit.SECONDS))throw new IOException("Original HapNe exceeded --timeout-seconds");result=p.exitValue();}
            finally{if(p.isAlive()){OwnedProcesses.descendants(p).forEach(ProcessHandle::destroyForcibly);p.destroyForcibly();}}
        } finally {Files.deleteIfExists(worker);}
        try(var in=Files.newBufferedReader(log)){
            for(String line;(line=in.readLine())!=null;) {
                if(line.startsWith("SKIP3.")||line.startsWith("FAIL2.")||line.startsWith("WARNING."))warnings.add(line);
                if(line.startsWith("WARNING:root:"))warnings.add("Original HapNe warning. "+line.substring(13));
                if(line.contains("RuntimeWarning:"))warnings.add("Original HapNe reported a numerical warning. Review external.log and the density of the retained arm bins.");
            }
        }
        if(result==3){warnings.add("SKIP3. Restore the missing dependency or requested inputs and rerun in a fresh directory.");return 3;}
        if(result!=0){warnings.add("FAIL2. Original HapNe returned "+result+". Inspect diagnostics/external.log and rerun in a fresh directory.");return 2;}
        return 0;
    }
}
