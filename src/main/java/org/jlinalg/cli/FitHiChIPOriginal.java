/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;

/** Run verified FitHiChIP source with the published peak-anchored coverage regression. */
final class FitHiChIPOriginal {
    private FitHiChIPOriginal() {}
    static final String SETUP="Install the original in Linux with tools/literature/fithichip/install_original.py or provide --source-dir, --bin-dir and --r-library. See docs/literature/fithichip/ORIGINAL.md.";
    static final String HELP="""
        fit-hichip call-original (--map FILE.cool|FILE.mcool | --contacts BEDPE_COUNTS)
            --peaks BED --chrom-sizes FILE --out NEW [--source-dir DIR --bin-dir DIR --r-library DIR]
            [--release publication-era|11.0 --resolution 1000 --min-distance 1000 --max-distance 2000000]
            [--interaction-type 1|2|3|4|5 --background loose|strict --fdr 0.01 --merge 1|0]
            [--python PATH --interact-schema FILE --timeout-seconds 21600]
        Uses original FitHiChIP coverage bias regression. Types are peak/peak, peak/nonpeak,
        peak/all, all/all, or all four fits. A .mcool path selects the declared resolution.
        The 2024 study reports settings and no source commit. Publication-era selects the
        April 2024 source supporting .mcool. See products.tsv, run.log and WARNINGS.md.
        """;
    static int run(String op,String[] args,PrintStream out,PrintStream err) {
        if(args.length==0 || (args.length==1 && Set.of("--help","-h","help").contains(args[0]))) {
            out.print(HELP);return 0;
        }
        try {
            if(!"call-original".equals(op))throw new IllegalArgumentException("Unknown FitHiChIP operation "+op);
            var opts=FollowupSupport.options(args,Set.of("out","map","contacts","peaks","chrom-sizes","source-dir","bin-dir","r-library","release","resolution","min-distance","max-distance","interaction-type","background","fdr","merge","python","interact-schema","timeout-seconds"));
            return VariantScoreAnalysis.execute("fit-hichip",op,opts,out,err,(dir,manifest,warnings)->execute(opts,dir,manifest,warnings));
        } catch(IllegalArgumentException e){err.println("FAIL2. "+e.getMessage());return 2;}
    }
    // The original awk compares formatted decimal strings. Exponent notation can select every contact.
    static String plainFdr(double fdr) {
        if (!(fdr > 0 && fdr <= 1)) {
            throw new IllegalArgumentException("--fdr must be greater than zero and at most one");
        }
        return java.math.BigDecimal.valueOf(fdr).stripTrailingZeros().toPlainString();
    }
    private static void add(List<String> cmd,String key,Object value){cmd.add("--"+key);cmd.add(value.toString());}
    private static void execute(Map<String,String> opts,Path dir,Map<String,Object> manifest,List<String>warnings) throws Exception {
        if(opts.containsKey("map")==opts.containsKey("contacts"))throw new IllegalArgumentException("Supply exactly one of --map or --contacts");
        String release=opts.getOrDefault("release","publication-era");
        if(!Set.of("publication-era","11.0").contains(release))throw new IllegalArgumentException("Choose --release publication-era or 11.0");
        int resolution=FollowupSupport.integer(opts,"resolution",1000,1,Integer.MAX_VALUE);
        int lower=FollowupSupport.integer(opts,"min-distance",1000,0,Integer.MAX_VALUE);
        int upper=FollowupSupport.integer(opts,"max-distance",2000000,1,Integer.MAX_VALUE);
        if(upper<=lower)throw new IllegalArgumentException("--max-distance must exceed --min-distance");
        String fdr=plainFdr(FollowupSupport.number(opts,"fdr",0.01));
        int type=FollowupSupport.integer(opts,"interaction-type",5,1,5);
        int merge=FollowupSupport.integer(opts,"merge",1,0,1);
        String background=opts.getOrDefault("background","loose");
        if(!Set.of("loose","strict").contains(background))throw new IllegalArgumentException("Choose --background loose or strict");
        if(background.equals("strict") && type!=3 && type!=5)throw new IllegalArgumentException("Stringent background applies to the peak/all foreground");
        int timeout=FollowupSupport.integer(opts,"timeout-seconds",21600,1,604800);
        Path driver=dir.resolve("original.py");
        try(var in=FitHiChIPOriginal.class.getResourceAsStream("/org/jlinalg/cli/fithichip/original.py")){
            if(in==null)throw new IOException("Missing packaged FitHiChIP bridge");Files.copy(in,driver);
        }
        String python=opts.getOrDefault("python",System.getenv().getOrDefault("FITHICHIP_PYTHON","python3"));
        if(python.contains("/") || python.contains("\\"))python=Path.of(python).toAbsolutePath().normalize().toString();
        var cmd=new ArrayList<>(List.of(python,"-I","-B",driver.toAbsolutePath().toString()));
        String kind=opts.containsKey("map")?"map":"contacts";
        var hashes=new LinkedHashMap<Path,String>();
        for(String key:List.of(kind,"peaks","chrom-sizes")){
            String path=FollowupSupport.required(opts,key);
            Path input=Path.of(path).toAbsolutePath().normalize();
            if(!Files.isRegularFile(input))throw new VariantScoreAnalysis.Unavailable("Input unavailable: "+input);
            hashes.put(input,FollowupSupport.hash(input));add(cmd,key,input);
        }
        String tree=opts.getOrDefault("source-dir",System.getenv("FITHICHIP_HOME"));
        if(tree==null || tree.isBlank())throw new VariantScoreAnalysis.Unavailable("Missing original FitHiChIP source installation. "+SETUP);
        add(cmd,"source-dir",Path.of(tree).toAbsolutePath().normalize());
        for(String key:List.of("bin-dir","r-library","interact-schema"))
            if(opts.containsKey(key))add(cmd,key,Path.of(opts.get(key)).toAbsolutePath().normalize());
        add(cmd,"release",release);add(cmd,"resolution",resolution);add(cmd,"min-distance",lower);add(cmd,"max-distance",upper);
        add(cmd,"interaction-type",type);add(cmd,"merge",merge);add(cmd,"background",background);add(cmd,"fdr",fdr);
        if(!System.getProperty("os.name","").toLowerCase(Locale.ROOT).contains("linux"))throw new VariantScoreAnalysis.Unavailable("The original FitHiChIP bash/R workflow requires a Linux installation. Use the configured Linux host and rerun there");
        Path scratch=Files.createTempDirectory(Path.of("/tmp"),"omicsmatic-fithichip-");
        add(cmd,"scratch",scratch);
        Path log=dir.resolve("bridge.log");Process process;
        try{
            try{process=new ProcessBuilder(cmd).directory(dir.toFile()).redirectErrorStream(true).redirectOutput(log.toFile()).start();}
            catch(IOException e){throw new VariantScoreAnalysis.Unavailable("Unable to start Python 3. "+SETUP);}
            try{
                process.getOutputStream().close();
                if(!process.waitFor(timeout,TimeUnit.SECONDS))throw new IOException("FitHiChIP timed out. Increase --timeout-seconds or use a bounded matrix");
            }finally{
                if(process.isAlive()){
                    OwnedProcesses.descendants(process).forEach(ProcessHandle::destroyForcibly);
                    process.destroyForcibly();
                    process.waitFor(10,TimeUnit.SECONDS);
                }
            }
        }finally{FollowupSupport.removeTree(scratch);}
        Files.delete(driver);
        if(process.exitValue()!=0){
            String detail;
            try(var lines=Files.lines(log)){detail=lines.reduce((a,b)->b).orElse("Original pipeline failed");}
            if(process.exitValue()==3)throw new VariantScoreAnalysis.Unavailable(detail+". "+SETUP);
            throw new IOException(detail);
        }
        for(var entry:hashes.entrySet())if(!entry.getValue().equals(FollowupSupport.hash(entry.getKey())))throw new IOException("Input changed during analysis: "+entry.getKey());
        var inputs=new LinkedHashMap<String,String>();hashes.forEach((p,h)->inputs.put(p.toString(),h));
        manifest.put("input_sha256",inputs);
        manifest.put("original_source",Files.readString(dir.resolve("source.json")));
        if(Files.exists(dir.resolve("upstream-warnings.txt")))warnings.addAll(Files.readAllLines(dir.resolve("upstream-warnings.txt")));
    }
}
