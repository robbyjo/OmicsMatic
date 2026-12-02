/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;
import static org.jlinalg.cli.FollowupSupport.*;

final class SoftImputeCli {
    private static final String INSTALL = "Install R with Matrix and run tools/literature/install_softimpute.py --allow-install --rscript R_SCRIPT --library NEW_LIBRARY --report REPORT. Supply the library to OmicsMatic. Skip the requested R analysis where installation is unavailable.";
    private static final Set<String> COMMON = Set.of("profile","input","id-column","out","standardize");
    private static final Set<String> ORIGINAL = Set.of("rscript","library","seed","timeout");
    private static final Set<String> SOLVER = Set.of("rank","lambdas","max-iterations","tolerance");
    private SoftImputeCli() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length==0 || Arrays.asList(args).contains("--help")) {
            out.println("""
                    softimpute --profile mdd|cv|fixed|svd-java --input PHENOTYPES.csv --id-column ID --out NEW_DIR
                    mdd       Published depression-study ALS with standardized traits, adaptive warm starts,
                              ten folds and 100 candidate penalties. Options: --folds, --lambda-count,
                              --mask-fraction 0..1 (exclusive upper limit), --mask-mode copy|random.
                    cv        Score the supplied --lambdas on held-out observed cells with --folds 5 or 10.
                    fixed     Fit one supplied --lambdas value with the original solver.
                    svd-java  Fit one penalty by soft-thresholded SVD in Java.
                    cv/fixed accept --solver als|svd. All three general profiles accept --rank,
                    --standardize true|false, --max-iterations and --tolerance.
                    R profiles accept --rscript, --library, --seed and --timeout (seconds).
                    """);
            return 0;
        }
        try {
            var keys=new HashSet<>(COMMON);
            keys.addAll(ORIGINAL);keys.addAll(SOLVER);keys.addAll(Set.of("solver","folds","lambda-count","mask-mode","mask-fraction"));
            var o=options(args,keys);
            int[] status={0};
            externalTransaction(o,"softimpute",(dir,manifest)->{
                Path work=Files.createDirectory(dir.resolve("work"));
                String notes="";
                try {
                    var cfg=settings(o);
                    manifest.put("analysis_settings",cfg);
                    Path staging=work.resolve("candidate");
                    if (cfg.get("profile").equals("svd-java")) {
                        Files.createDirectory(staging);
                        notes=SoftImputeSvd.run(cfg,staging);
                    } else {
                        notes=upstream(o,cfg,work,dir.resolve("external.log"));
                    }
                    if (cfg.get("standardize").equals("true"))
                        notes+="Results are on the standardized trait scale. Use scale.csv to convert predictions to the input units.\n";
                    Files.move(staging,dir.resolve("results"));
                } catch (Unavailable missing) {
                    status[0]=3;notes=missing.getMessage()+"\n\n"+INSTALL;
                } catch (Exception failure) {
                    status[0]=2;notes=failure.getMessage()+"\nCheck input values and settings, then rerun in a fresh directory. See external.log when present.";
                } finally {
                    try (var entries=Files.walk(work)) {
                        for (Path p : entries.sorted(Comparator.reverseOrder()).toList()) Files.delete(p);
                    }
                }
                String state=switch (status[0]) {case 0->"completed";case 3->"skipped-dependency-unavailable";default->"failed";};
                manifest.put("analysis_status",state);
                Files.writeString(dir.resolve("analysis-status.json"),FastpJson.json(Map.of("status",state,"exit",status[0])));
                if (notes.isBlank()) notes="The requested fit finished. Use fit.csv for the selected penalty and effective rank.";
                Files.writeString(dir.resolve("WARNINGS.md"),"# SOFTIMPUTE "+state.toUpperCase(Locale.ROOT)+"\n\n"+notes+"\n");
            });
            Path dest=Path.of(o.get("out")).toAbsolutePath();
            err.println("SOFTIMPUTE: read "+dest.resolve("WARNINGS.md"));
            if (status[0]==0) out.println("SoftImpute results: "+dest.resolve("results"));
            return status[0];
        } catch (Exception failure) {err.println("SOFTIMPUTE FAILED: "+failure.getMessage());return 2;}
    }

    private static Map<String,String> settings(Map<String,String> o) throws IOException {
        String profile=required(o,"profile");
        var allowed=new HashSet<>(COMMON);
        if (!profile.equals("svd-java")) allowed.addAll(ORIGINAL);
        switch (profile) {
            case "mdd" -> allowed.addAll(Set.of("folds","lambda-count","mask-mode","mask-fraction"));
            case "cv","fixed","svd-java" -> {
                allowed.addAll(SOLVER);
                if (!profile.equals("svd-java")) allowed.add("solver");
                if (profile.equals("cv")) allowed.add("folds");
            }
            default -> throw new IOException("Unknown SoftImpute profile "+profile);
        }
        var unused=new TreeSet<>(o.keySet());unused.removeAll(allowed);
        if (!unused.isEmpty()) throw new IOException("Options incompatible with "+profile+": "+unused);
        Path input=Path.of(required(o,"input")).toAbsolutePath().normalize();
        if (!Files.isRegularFile(input) || !input.getFileName().toString().toLowerCase(Locale.ROOT).endsWith(".csv"))
            throw new IOException("Supply a readable input .csv file");
        var cfg=new TreeMap<String,String>();
        cfg.put("profile",profile);cfg.put("input",input.toString());cfg.put("id-column",required(o,"id-column"));
        boolean mdd=profile.equals("mdd");
        boolean standard=bool(o,"standardize",mdd);
        if (mdd && !standard) throw new IOException("The published mdd profile requires standardized traits");
        cfg.put("standardize",Boolean.toString(standard));
        if (!profile.equals("svd-java")) {
            cfg.put("seed",Integer.toString(integer(o,"seed",1234,0,Integer.MAX_VALUE)));
            if (o.containsKey("library")) cfg.put("library",Path.of(required(o,"library")).toAbsolutePath().normalize().toString());
        }
        if (profile.equals("cv") || mdd) cfg.put("folds",Integer.toString(integer(o,"folds",10,2,1000)));
        if (mdd) {
            cfg.put("lambda-count",Integer.toString(integer(o,"lambda-count",100,2,10000)));
            double fraction=number(o,"mask-fraction",0);
            String mask=o.getOrDefault("mask-mode","copy");
            if (!Set.of("copy","random").contains(mask) || fraction<0 || fraction>=1 || (o.containsKey("mask-mode") && fraction==0))
                throw new IOException("Set a positive --mask-fraction below one when choosing --mask-mode copy or random");
            cfg.put("mask-mode",mask);cfg.put("mask-fraction",Double.toString(fraction));
        } else {
            String solver=o.getOrDefault("solver",profile.equals("svd-java")?"svd":"als");
            if (!Set.of("als","svd").contains(solver)) throw new IOException("Select --solver als or svd");
            cfg.put("solver",solver);
            var values=new LinkedHashSet<Double>();
            for (String x : required(o,"lambdas").split(",",-1)) {
                double v=finite(x,"lambda");
                if (v<0 || !values.add(v)) throw new IOException("Each lambda must be nonnegative and distinct");
            }
            if (profile.equals("cv") ? values.size()<2 : values.size()!=1) throw new IOException("Use a penalty grid for cv and one penalty for a fixed fit");
            cfg.put("lambdas",String.join(",",values.stream().map(String::valueOf).toList()));
            cfg.put("rank",Integer.toString(integer(o,"rank",2,1,1000000)));
            cfg.put("max-iterations",Integer.toString(integer(o,"max-iterations",100,1,1000000)));
            double tol=number(o,"tolerance",1e-5);
            if (tol<=0 || tol>=1) throw new IOException("Use a positive tolerance below one");
            cfg.put("tolerance",Double.toString(tol));
        }
        return cfg;
    }

    private static final class Unavailable extends IOException {
        private static final long serialVersionUID = 1L;
        Unavailable(String message) {super(message);}
    }

    private static String upstream(Map<String,String> options,Map<String,String> cfg,Path work,Path log) throws Exception {
        int timeout=integer(options,"timeout",86400,1,604800);
        for (String name : List.of("my_softImpute.R","driver.R")) {
            try (var in=SoftImputeCli.class.getResourceAsStream("/org/jlinalg/omics/softimpute/"+name)) {
                if (in==null) throw new IOException("Missing packaged resource "+name);
                Files.copy(in,work.resolve(name));
            }
        }
        if (!hash(work.resolve("my_softImpute.R")).equals("958f8728841d886581c7852e48a526b4323e3f39058605f31e0155049a04c775"))
            throw new IOException("Published study wrapper checksum differs");
        var command=new ArrayList<>(List.of(executable(options.getOrDefault("rscript","Rscript")),"--vanilla","driver.R"));
        cfg.forEach((k,v)->{command.add(k);command.add(v);});
        Process process;
        try {process=new ProcessBuilder(command).directory(work.toFile()).redirectErrorStream(true).redirectOutput(log.toFile()).start();}
        catch (IOException cannotStart) {throw new Unavailable("Rscript could not start: "+cannotStart.getMessage());}
        try {
            if (!process.waitFor(timeout,TimeUnit.SECONDS)) throw new IOException("R fit timed out after "+timeout+" seconds");
        } finally {
            if (process.isAlive()) { OwnedProcesses.descendants(process).forEach(ProcessHandle::destroyForcibly);process.destroyForcibly();process.waitFor(); }
        }
        if (process.exitValue()==3 && Files.isRegularFile(work.resolve("dependency.txt"))) throw new Unavailable(Files.readString(work.resolve("dependency.txt")).strip());
        if (process.exitValue()!=0) {
            try (var f=new RandomAccessFile(log.toFile(),"r")) {
                f.seek(Math.max(0,f.length()-1600));
                byte[] tail=new byte[(int)(f.length()-f.getFilePointer())];f.readFully(tail);
                throw new IOException("Original R workflow exited "+process.exitValue()+".\n"+new String(tail,StandardCharsets.UTF_8).strip());
            }
        }
        Path warnings=work.resolve("upstream-warnings.txt");
        return Files.exists(warnings) ? "Upstream warnings (occurrences and message)\n\n"+Files.readString(warnings)+"\n" : "";
    }
}
