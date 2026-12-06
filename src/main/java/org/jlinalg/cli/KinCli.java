/* Copyright (C) 2026 JLinAlg contributors. SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.Gson;
import com.google.gson.JsonParser;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.*;
import java.nio.file.attribute.BasicFileAttributes;
import java.util.*;
import java.util.concurrent.TimeUnit;

final class KinCli {
    private KinCli() { }
    private static final String HELP = """
        kin prepare --bam-dir DIR --bed SNP.bed --targets TARGETS.txt --contamination 0|DIVERGENCE|1
          [--estimates TSV] [--divergence-vcf FILE.vcf.gz --target-id ID --contaminant-id ID]
          [--interval 1000000|10000000] [--threshold N] [--cores N] [--roh 0|1] [--p0 P]
          [--noisy-windows FILE] [--chromosomes N] [--sort-index 0|1] --out NEW_DIR
        kin infer --input PREPARED_DIR [--roh-dir ALTERNATE_PREPARATION_ROOT] [--p0 P]
          [--threshold N] [--cores N] --out NEW_DIR
        kin summarize --input ORIGINAL_KIN_DIR --targets TARGET_LIST --out NEW_DIR
        kin compare --expected REPORT.tsv --observed REPORT.tsv --out NEW_DIR

        prepare and infer support --python PYTHON and --timeout-seconds N. Install the original
        KIN and KINgaroo Python packages from the documented commit in that Python environment.
        prepare writes its complete original working files under results/. Give that directory to infer.
        infer writes the complete ten-model results under results/ and records pair-status.tsv separately.
        Pairs with ten or fewer informative windows have no fitted relationship. Inspect WARNINGS.md.
        SKIP3 identifies missing software or scientific inputs. FAIL2 identifies failed validation or
        an upstream error. Correct the cause and retry with a new output directory.
        """;
    private static final Set<String> PREPARE = Set.of("bam-dir","bed","targets","contamination","estimates","divergence-vcf",
        "target-id","contaminant-id","interval","threshold","cores","roh","p0","noisy-windows","chromosomes","sort-index");
    private static final Set<String> INFER = Set.of("input","roh-dir","p0","threshold","cores");
    private static final Set<String> FILES = Set.of("bam-dir","bed","targets","divergence-vcf","noisy-windows","estimates","input","roh-dir");

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length > 0 && args[0].equals("summarize"))
            return KinSummaryCli.run(Arrays.copyOfRange(args,1,args.length),out,err);
        if (args.length > 0 && args[0].equals("compare"))
            return KinSummaryCli.compare(Arrays.copyOfRange(args,1,args.length),out,err);
        if (args.length == 0 || Arrays.asList(args).contains("--help")) { out.print(HELP); return 0; }
        try {
            String op=args[0];
            if (!op.equals("infer") && !op.equals("prepare")) throw new IllegalArgumentException("Choose prepare, infer, summarize or compare");
            var allowed = new HashSet<>(op.equals("infer") ? INFER : PREPARE);
            allowed.addAll(List.of("out","python","timeout-seconds"));
            var options=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),allowed);
            int[] result={0};
            FollowupSupport.externalTransaction(options,"kin-"+op,(stage,m) -> {
                Path work=Files.createDirectory(stage.resolve("work"));
                try {
                    validate(op,options);
                    result[0]=execute(op,options,stage,work,m);
                } catch (IOException | IllegalArgumentException failure) {
                    result[0]=2;
                    Files.writeString(stage.resolve("WARNINGS.md"),"FAIL2. "+failure.getMessage()+"\nCorrect the input or options and retry in a new directory.\n");
                } finally {
                    deleteWorkingFiles(work);
                }
                m.put("analysis_status",result[0]==3 ? "skipped" : result[0]!=0 ? "failed" :
                    Files.exists(stage.resolve("WARNINGS.md")) ? "completed-with-warnings" : "completed");
            });
            Path warning=Path.of(options.get("out"),"WARNINGS.md");
            if (Files.isRegularFile(warning)) err.print(Files.readString(warning));
            if (result[0]==0) out.println("Wrote KIN "+op+" results to "+options.get("out"));
            return result[0];
        } catch (Exception e) {
            err.println("FAIL2. "+e.getMessage()+". See kin --help.");
            return 2;
        }
    }

    static void validate(String op, Map<String,String> o) {
        if (op.equals("infer")) FollowupSupport.required(o,"input");
        else {
            for (String k:List.of("bam-dir","bed","targets","contamination")) FollowupSupport.required(o,k);
            double contamination=FollowupSupport.number(o,"contamination",0);
            if (contamination<0 || contamination>1) throw new IllegalArgumentException("--contamination must be in [0,1]");
            if (contamination>0) FollowupSupport.required(o,"estimates");
            else if (o.containsKey("estimates")) throw new IllegalArgumentException("--estimates requires nonzero contamination correction");
            for (String k:List.of("divergence-vcf","target-id","contaminant-id")) {
                if (contamination==1) FollowupSupport.required(o,k);
                else if (o.containsKey(k)) throw new IllegalArgumentException("--"+k+" requires --contamination 1");
            }
            if (o.containsKey("interval") && !Set.of("1000000","10000000").contains(o.get("interval")))
                throw new IllegalArgumentException("The two supported --interval values are 1000000 and 10000000");
            for (String k:List.of("roh","sort-index")) if (o.containsKey(k)) FollowupSupport.integer(o,k,1,0,1);
        }
        for (String k:List.of("cores","chromosomes","timeout-seconds","threshold"))
            if (o.containsKey(k)) FollowupSupport.integer(o,k,1,k.equals("threshold")?0:1,Integer.MAX_VALUE);
        if (o.containsKey("p0")) {
            double p=FollowupSupport.number(o,"p0",0);
            if (p<=0 || p>=1) throw new IllegalArgumentException("--p0 must be strictly between 0 and 1");
        }
    }

    private static int execute(String op, Map<String,String> options, Path stage, Path work, Map<String,Object> m) throws IOException, InterruptedException {
        Map<String,String> request = new LinkedHashMap<>(options);
        for (String key:FILES) if (request.containsKey(key))
            request.put(key,Path.of(FollowupSupport.required(options,key)).toAbsolutePath().normalize().toString());
        Path config=work.resolve("request.json"), driver=work.resolve("kin_driver.py");
        Files.writeString(config,new Gson().toJson(request));
        try (var resource=KinCli.class.getResourceAsStream("/org/jlinalg/omics/kin/kin_driver.py")) {
            if (resource==null) throw new IOException("Installed OmicsMatic JAR has no KIN runtime driver");
            Files.copy(resource,driver);
        }
        String python=FollowupSupport.executable(options.getOrDefault("python",System.getenv().getOrDefault("KIN_PYTHON","python")));
        Path runtimeLog=stage.resolve("runtime.log");
        Process child;
        try {
            child=new ProcessBuilder(python,"-B",driver.toString(),op,config.toString(),stage.toString())
                .directory(work.toFile()).redirectErrorStream(true).redirectOutput(runtimeLog.toFile()).start();
        } catch (IOException e) {
            Files.writeString(stage.resolve("WARNINGS.md"),"SKIP3. Cannot start "+python+". Set --python to the environment containing the original KIN packages and dependencies. Retry in a new directory.\n");
            return 3;
        }
        try {
            if (!options.containsKey("timeout-seconds")) child.waitFor();
            else if (!child.waitFor(Integer.parseInt(options.get("timeout-seconds")),TimeUnit.SECONDS))
                throw new IOException("KIN exceeded --timeout-seconds. See runtime.log");
            int rc=child.exitValue();
            m.put("driver_exit",rc);
            if (rc!=0) {
                if (!Files.isRegularFile(stage.resolve("WARNINGS.md"))) Files.writeString(stage.resolve("WARNINGS.md"),
                    "FAIL2. KIN driver exited "+rc+". Check runtime.log for the actual error and retry in a new directory.\n");
                return rc==3 ? 3 : 2;
            }
        } finally {
            if (child.isAlive()) {
                OwnedProcesses.descendants(child).forEach(ProcessHandle::destroyForcibly);
                child.destroyForcibly().onExit().join();
            }
        }
        Path summary=work.resolve("stage-summary.json");
        if (!Files.isRegularFile(summary) || !Files.isDirectory(work.resolve("results")))
            throw new IOException("KIN driver returned without a completed stage");
        var record=JsonParser.parseString(Files.readString(summary)).getAsJsonObject();
        if (!record.get("completed").getAsBoolean()) throw new IOException("KIN stage did not complete");
        m.put("upstream_exit",record.get("upstream_exit").getAsInt());
        for (String file:List.of("stage-summary.json","pair-status.tsv","hbd-status.tsv"))
            if (Files.exists(work.resolve(file))) Files.move(work.resolve(file),stage.resolve(file));
        Files.move(work.resolve("results"),stage.resolve("results"));
        return 0;
    }

    private static void deleteWorkingFiles(Path root) throws IOException {
        Files.walkFileTree(root,new SimpleFileVisitor<>() {
            @Override public FileVisitResult visitFile(Path file,BasicFileAttributes attrs) throws IOException {
                Files.delete(file); return FileVisitResult.CONTINUE;
            }
            @Override public FileVisitResult postVisitDirectory(Path dir,IOException e) throws IOException {
                if (e!=null) throw e;
                Files.delete(dir); return FileVisitResult.CONTINUE;
            }
        });
    }
}
