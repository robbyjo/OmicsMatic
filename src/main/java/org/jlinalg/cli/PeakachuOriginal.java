/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import java.util.concurrent.TimeUnit;

/** Run the installed original Peakachu only after validating data and model provenance. */
final class PeakachuOriginal {
    private PeakachuOriginal() {}
    private static final String SETUP="Use --python /path/to/venv/bin/python or PEAKACHU_PYTHON. Install original 2.3 with tools/literature/peakachu/install_original.py; see docs/literature/peakachu/ORIGINAL.md.";
    private static final Set<String> TRUSTED=Set.of(
        "e4872336b6be101bf736c0f7f8ca5f074ed86e8eeae15a49af3059dfdd17e3d7",
        "534b02c39d4853620853aa6ecb6cb2bd0be86fc2156efebc3924f840c4413238");
    static final String HELP="""
        peakachu score-original --map COOLER --chromosome chrN --resolution BP --model FILE --out NEW
            [--trusted-model-sha256 SHA256] [--weight weight|raw|COLUMN] [--lower 6 --upper 300 --minimum-prob 0.5]
        peakachu pool-original --scores scores.bedpe --resolution BP [--threshold 0.9] --out NEW
        peakachu train-original --map COOLER --positives POSITIVE.bedpe --resolution BP --out NEW
            [--weight weight|raw|COLUMN --width 5 --nproc 4 --seed N]
        peakachu depth-original --map COOLER [--min-distance BP] --out NEW
        All original commands accept --python PATH and --timeout-seconds N. Use a local .cool or
        .mcool::/resolutions/BP URI. --model accepts the two documented pinned upstream models.
        For an independently authenticated or locally trained forest explicitly supply its trusted SHA-256.
        Joblib/pickle can execute code. A hash copied from an untrusted model is insufficient.
        Read WARNINGS.md and runtime.tsv. Scoring and pooling produce eight-column BEDPE output.
        """;

    private static Set<String> allowed(String op) {
        var opts=new HashSet<>(Set.of("out","python","timeout-seconds"));
        opts.addAll(switch(op) {
            case "score-original" -> List.of("map","model","trusted-model-sha256","chromosome","resolution","weight","lower","upper","minimum-prob");
            case "train-original" -> List.of("map","positives","resolution","weight","width","nproc","seed");
            case "pool-original" -> List.of("scores","resolution","threshold");
            case "depth-original" -> List.of("map","min-distance");
            default -> throw new IllegalArgumentException("Unknown original operation: "+op);
        });
        return opts;
    }
    static int run(String op,String[] args,PrintStream out,PrintStream err) {
        if(args.length==0 || (args.length==1 && Set.of("--help","-h","help").contains(args[0]))) {
            out.print(HELP);return 0;
        }
        try {
            var opts=FollowupSupport.options(args,allowed(op));
            return VariantScoreAnalysis.execute("peakachu",op,opts,out,err,(dir,manifest,warnings)->fit(op,opts,dir,manifest,warnings));
        } catch(IllegalArgumentException e){err.println("FAIL2. "+e.getMessage());return 2;}
    }
    private static Path input(String file) throws Exception {
        Path p=Path.of(file).toAbsolutePath().normalize();
        if(!Files.isRegularFile(p))throw new VariantScoreAnalysis.Unavailable("Input file unavailable: "+p);
        return p;
    }
    private static void add(List<String> args,String key,Object value) {
        args.add("--"+key);args.add(value.toString());
    }
    private static double probability(Map<String,String> opts,String key,double fallback) {
        double n=FollowupSupport.number(opts,key,fallback);
        if(!(n>=0 && n<=1))throw new IllegalArgumentException("--"+key+" must be between zero and one");
        return n;
    }
    static void checkModel(String actual,String expected) {
        if(expected!=null) {
            if(!expected.matches("[0-9a-fA-F]{64}") || !actual.equalsIgnoreCase(expected))
                throw new IllegalArgumentException("Model SHA-256 differs from the trusted expected digest; scoring stopped before loading the pickle");
        } else if(!TRUSTED.contains(actual)) {
            throw new IllegalArgumentException("Unknown pickle digest. Authenticate its source independently, then pass --trusted-model-sha256, or use an official pinned forest. The model was not loaded");
        }
    }
    private static void fit(String op,Map<String,String> opts,Path dir,Map<String,Object> manifest,List<String> warnings) throws Exception {
        int seconds=FollowupSupport.integer(opts,"timeout-seconds",3600,1,86400);
        Path scratch=Files.createTempDirectory(dir,".original-");
        var hashes=new LinkedHashMap<Path,String>();
        try {
            Path driver=scratch.resolve("original.py");
            try(var in=PeakachuOriginal.class.getResourceAsStream("/org/jlinalg/cli/peakachu/original.py")){
                if(in==null)throw new IOException("Missing Peakachu bridge in packaged JAR");
                Files.copy(in,driver);
            }
            String python=opts.getOrDefault("python",System.getenv().getOrDefault("PEAKACHU_PYTHON","python3"));
            if(python.contains("/") || python.contains("\\"))python=Path.of(python).toAbsolutePath().normalize().toString();
            var cmd=new ArrayList<>(List.of(python,"-I","-B",driver.toAbsolutePath().toString(),op,dir.toAbsolutePath().toString()));
            if(!op.equals("pool-original")) {
                String[] uri=FollowupSupport.required(opts,"map").split("::",-1);
                if(uri.length>2 || (uri.length==2 && !uri[1].matches("/?[A-Za-z0-9_./-]+")))throw new IllegalArgumentException("Supply a local Cooler URI with an optional HDF5 group");
                Path map=input(uri[0]);hashes.put(map,FollowupSupport.hash(map));
                add(cmd,"map",map+(uri.length==2?"::"+uri[1]:""));
            }
            if(!op.equals("depth-original")) {
                FollowupSupport.required(opts,"resolution");
                add(cmd,"resolution",FollowupSupport.integer(opts,"resolution",10000,1,Integer.MAX_VALUE));
            }
            if(op.equals("train-original") || op.equals("score-original"))add(cmd,"weight",opts.getOrDefault("weight","weight"));
            switch(op) {
                case "score-original" -> {
                    String c=FollowupSupport.required(opts,"chromosome");
                    if(c.isBlank() || c.chars().anyMatch(Character::isISOControl))throw new IllegalArgumentException("Invalid chromosome name");
                    add(cmd,"chromosome",c);
                    int lower=FollowupSupport.integer(opts,"lower",6,0,Integer.MAX_VALUE);
                    int upper=FollowupSupport.integer(opts,"upper",300,lower,Integer.MAX_VALUE);
                    add(cmd,"lower",lower);add(cmd,"upper",upper);add(cmd,"minimum-prob",probability(opts,"minimum-prob",.5));
                    Path model=input(FollowupSupport.required(opts,"model"));
                    Path verified=scratch.resolve("verified-forest.pkl");
                    Files.copy(model,verified);
                    String digest=FollowupSupport.hash(verified);
                    checkModel(digest,opts.get("trusted-model-sha256"));
                    hashes.put(model,digest);manifest.put("verified_model_sha256",digest);
                    add(cmd,"model",verified.toAbsolutePath());
                }
                case "train-original" -> {
                    Path p=input(FollowupSupport.required(opts,"positives"));hashes.put(p,FollowupSupport.hash(p));add(cmd,"positives",p);
                    add(cmd,"width",FollowupSupport.integer(opts,"width",5,1,Integer.MAX_VALUE));
                    add(cmd,"nproc",FollowupSupport.integer(opts,"nproc",4,1,Integer.MAX_VALUE));
                    if(opts.containsKey("seed"))add(cmd,"seed",FollowupSupport.integer(opts,"seed",0,0,Integer.MAX_VALUE));
                }
                case "pool-original" -> {
                    Path p=input(FollowupSupport.required(opts,"scores"));hashes.put(p,FollowupSupport.hash(p));add(cmd,"scores",p);
                    add(cmd,"threshold",probability(opts,"threshold",.9));
                }
                case "depth-original" -> add(cmd,"min-distance",FollowupSupport.integer(opts,"min-distance",0,0,Integer.MAX_VALUE));
            }
            Path log=dir.resolve("original.log");Process process;
            try{process=new ProcessBuilder(cmd).directory(dir.toFile()).redirectErrorStream(true).redirectOutput(log.toFile()).start();}
            catch(IOException e){throw new VariantScoreAnalysis.Unavailable("Unable to start Python. "+SETUP);}
            try {
                process.getOutputStream().close();
                if(!process.waitFor(seconds,TimeUnit.SECONDS))throw new IOException("Peakachu timed out. Use --timeout-seconds or a smaller map.");
            } finally {
                if(process.isAlive()){OwnedProcesses.descendants(process).forEach(ProcessHandle::destroyForcibly);process.destroyForcibly();}
            }
            List<String> diagnostics=Files.readAllLines(log);
            if(process.exitValue()!=0) {
                String detail=String.join(" ",diagnostics.subList(Math.max(0,diagnostics.size()-8),diagnostics.size()));
                if(process.exitValue()==3)throw new VariantScoreAnalysis.Unavailable(detail+" "+SETUP);
                throw new IOException("Original Peakachu failed. "+detail);
            }
            if(Files.isRegularFile(dir.resolve("upstream-warnings.txt")))warnings.addAll(Files.readAllLines(dir.resolve("upstream-warnings.txt")));
            diagnostics.stream().filter(s->s.contains("Warning:")).distinct().limit(8).forEach(warnings::add);
            for(var h:hashes.entrySet())if(!FollowupSupport.hash(h.getKey()).equals(h.getValue()))throw new IOException("Input changed during original analysis: "+h.getKey());
            manifest.put("original_runtime",Files.readAllLines(dir.resolve("runtime.tsv")));
            var inputHashes=new LinkedHashMap<String,String>();
            hashes.forEach((p,h)->inputHashes.put(p.toString(),h));manifest.put("input_sha256",inputHashes);
        } finally {FollowupSupport.removeTree(scratch);}
    }
}
