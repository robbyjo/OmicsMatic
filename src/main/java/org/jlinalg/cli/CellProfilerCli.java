/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;
import java.util.regex.Pattern;

/** Execute original headless CellProfiler and qualify the exported objects, measurements or images. */
final class CellProfilerCli {
    private CellProfilerCli() { }
    private static final Set<String> KEYS=Set.of("pipeline","runtime","version","image-dir","file-list","out",
            "plugins-dir","data-file","groups","first","last","timeout-seconds","work-dir");
    private static final String HELP="""
        cellprofiler run --pipeline FILE.cppipe|FILE.cpproj --runtime /path/to/cellprofiler
            --version 4.2.4|4.2.5|4.2.6 (--image-dir DIR | --file-list FILE) --out NEW_DIR
            [--plugins-dir DIR] [--data-file LOAD_DATA.csv] [--groups Key=Value,Other=Value]
            [--first IMAGE_SET] [--last IMAGE_SET] [--timeout-seconds 7200] [--work-dir SCRATCH_BASE]
        cellprofiler measure --help

        Use a trusted CellProfiler pipeline, runtime and plugins installed for this operating system.
        Use one local image path per UTF-8 file-list line. Relative paths are resolved beside the list.
        The selected runtime must print the requested version. Projects use their indexed pipeline
        and the supplied image list. Recognized external output destinations are recorded and relocated.
        Configure output modules to use the default output folder or a staged image folder.
        Optional scratch must have no dot-prefixed ancestors so standard Images filters can select the files.
        Scientific outputs are published under results/. Run diagnostics and export details are retained.
        Missing prerequisites return SKIP3. A failed pipeline or missing scientific export returns FAIL2.
        """;

    static int run(String[] args,PrintStream out,PrintStream err) {
        if (args.length>0 && args[0].equals("measure")) return CellProfilerMeasureCli.run(args,out,err);
        if (Arrays.equals(args,new String[]{"--help"}) || Arrays.equals(args,new String[]{"run","--help"})) {
            out.print(HELP);return 0;
        }
        try {
            if (args.length==0 || !args[0].equals("run")) throw new IOException("Choose cellprofiler run or cellprofiler measure.");
            var opts=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),KEYS);
            for (String key:List.of("pipeline","runtime","version","out")) FollowupSupport.required(opts,key);
            if (opts.containsKey("image-dir")==opts.containsKey("file-list"))
                throw new IOException("Supply exactly one of --image-dir and --file-list.");
            if (!Set.of("4.2.4","4.2.5","4.2.6").contains(opts.get("version")))
                throw new IOException("Supported headless versions are 4.2.4, 4.2.5 and 4.2.6.");
            int first=FollowupSupport.integer(opts,"first",1,1,Integer.MAX_VALUE);
            int last=FollowupSupport.integer(opts,"last",Integer.MAX_VALUE,first,Integer.MAX_VALUE);
            int timeout=FollowupSupport.integer(opts,"timeout-seconds",7200,1,Integer.MAX_VALUE);
            if (opts.containsKey("groups")) {
                Set<String> keys=new HashSet<>();
                for (String kv:opts.get("groups").split(",",-1)) {
                    String[] pair=kv.split("=",-1);
                    if (pair.length!=2 || pair[0].isBlank() || pair[1].isBlank() || !keys.add(pair[0]))
                        throw new IOException("Use distinct --groups Key=Value pairs separated by commas.");
                }
            }
            int[] status={2};
            FollowupSupport.externalTransaction(Map.of("out",opts.get("out")),"cellprofiler-headless",(dest,manifest)->{
                Path work=null;
                String message=null;
                try {
                    work=newWork(dest,opts.get("work-dir"));
                    execute(opts,first,last,timeout,dest,work,manifest);
                    status[0]=0;
                } catch (NoSuchFileException missing) {
                    status[0]=3;
                    message="SKIP3. Supply the missing input, plugin directory or original runtime: "+missing.getMessage();
                } catch (Unavailable missing) {
                    status[0]=3;message="SKIP3. "+missing.getMessage();
                } catch (Exception failure) {
                    if (failure instanceof InterruptedException) Thread.currentThread().interrupt();
                    message="FAIL2. "+failure+" Inspect diagnostics, correct the pipeline or inputs and retry in a new directory.";
                } finally {
                    if (work!=null) PredictDbTraining.remove(work);
                }
                manifest.put("options",opts);
                manifest.put("analysis_status",status[0]==0?"completed":status[0]==3?"skipped":"failed");
                if (message!=null) {Files.writeString(dest.resolve("WARNINGS.md"),message+"\n");err.println(message);}
            });
            if (status[0]==0) out.println("Wrote "+Path.of(opts.get("out"),"results"));
            return status[0];
        } catch (Exception problem) {
            err.println("FAIL2. "+problem.getMessage()+" See cellprofiler run --help.");return 2;
        }
    }

    private static void execute(Map<String,String> options,int first,int last,int timeout,Path dest,Path work,
                                Map<String,Object> manifest) throws Exception {
        Path project=CellProfilerInputs.file(options.get("pipeline"));
        Path runtime=CellProfilerInputs.file(options.get("runtime"));
        boolean fromDir=options.containsKey("image-dir");
        Path source=Path.of(options.get(fromDir?"image-dir":"file-list")).toRealPath();
        Path plugins=options.containsKey("plugins-dir")?Path.of(options.get("plugins-dir")).toRealPath():null;
        if (plugins!=null && !Files.isDirectory(plugins)) throw new IOException("Expected --plugins-dir to be a directory.");
        Path data=options.containsKey("data-file")?CellProfilerInputs.file(options.get("data-file")):null;
        if (!Files.isExecutable(runtime)) throw new Unavailable("Supply an executable CellProfiler application: "+runtime);
        var diagnostic=Files.createDirectory(dest.resolve("diagnostics"));
        Path tmp=Files.createDirectory(work.resolve("tmp"));
        List<String> prefix=List.of(runtime.toString());
        var versionCall=new ArrayList<>(prefix); versionCall.add("--version");
        Path versionLog=diagnostic.resolve("version.log");
        int versionStatus=invoke(versionCall,work,tmp,versionLog,Math.min(180,timeout));
        String banner=boundedLog(versionLog);
        String exact=Pattern.quote(options.get("version"));
        if (versionStatus!=0) throw new Unavailable("The selected CellProfiler installation could not start: exit "+versionStatus+
                ". Check diagnostics/version.log, install its recorded dependencies and retry.");
        if (!banner.lines().map(String::strip).anyMatch(s->s.matches("(?i)(?:CellProfiler(?: version)?\\s+)?v?"+exact)))
            throw new IOException("CellProfiler did not report the requested version "+options.get("version")+". See diagnostics/version.log.");
        manifest.put("runtime_version",options.get("version"));
        manifest.put("runtime_entry_sha256",FollowupSupport.hash(runtime));
        manifest.put("source_project_sha256",FollowupSupport.hash(project));
        var staged=CellProfilerInputs.stage(work,project,source,fromDir,Path.of(options.get("out")));
        manifest.put("staged_pipeline_sha256",FollowupSupport.hash(staged.pipeline()));
        manifest.put("input_files_sha256",staged.originals());
        manifest.put("staged_setting_changes",staged.redirects());
        if (!fromDir) manifest.put("source_file_list_sha256",FollowupSupport.hash(source));
        Path exports=Files.createDirectory(work.resolve("exports")),done=work.resolve("done.txt");
        var command=new ArrayList<>(prefix);
        command.addAll(List.of("-c","-r","-p",staged.pipeline().toString(),"-i",staged.directory().toString(),
                "--file-list",staged.list().toString(),"-o",exports.toString(),"-t",tmp.toString(),"-d",done.toString()));
        if (options.containsKey("first")) command.addAll(List.of("-f",Integer.toString(first)));
        if (options.containsKey("last")) command.addAll(List.of("-l",Integer.toString(last)));
        if (options.containsKey("groups")) command.addAll(List.of("-g",options.get("groups")));
        if (plugins!=null) {
            var hashes=new TreeMap<String,String>();
            try (var paths=Files.walk(plugins)) {
                for (Path p:paths.filter(p->Files.isRegularFile(p) && p.toString().endsWith(".py")).toList())
                    hashes.put(plugins.relativize(p).toString(),FollowupSupport.hash(p));
            }
            manifest.put("plugin_sources_sha256",hashes);
            command.addAll(List.of("--plugins-directory",plugins.toString()));
        }
        if (data!=null) {
            manifest.put("load_data_csv_sha256",FollowupSupport.hash(data));
            command.addAll(List.of("--data-file",data.toString()));
        }
        manifest.put("command",command.subList(prefix.size()-1,command.size()));
        int exit=invoke(command,work,tmp,diagnostic.resolve("pipeline.log"),timeout);
        String completion=Files.isRegularFile(done) && Files.size(done)<4096?Files.readString(done).strip():"missing";
        manifest.put("process_exit",exit);manifest.put("done_file",completion);
        if (exit!=0 || !completion.equals("Complete")) throw new IOException("Original CellProfiler exit "+exit+", done-file "+completion+". Check image names, Images/NamesAndTypes selection, metadata groups and output settings in the original pipeline. See diagnostics/pipeline.log.");
        CellProfilerInputs.collectSiblingOutputs(staged,exports);
        var audit=CellProfilerExports.audit(exports);
        NextflowFiles.writeJson(dest.resolve("exports.json"),audit);
        CellProfilerExports.publish(exports,dest);
    }

    /** Standard CellProfiler Images predicates exclude every path containing a dot-prefixed directory. */
    static Path newWork(Path transaction,String selected) throws IOException {
        Path base=selected==null?transaction.toRealPath().getParent():Path.of(selected).toRealPath();
        if (selected==null && dotDirectory(base)) base=Path.of(System.getProperty("java.io.tmpdir")).toRealPath();
        if (dotDirectory(base) || !Files.isDirectory(base)) throw new IOException("Choose --work-dir on a writable path with no dot-prefixed directories.");
        return Files.createTempDirectory(base,"cellprofiler-work-");
    }

    private static boolean dotDirectory(Path base) {
        for (Path part:base) if (part.toString().startsWith(".")) return true;
        return false;
    }

    private static class Unavailable extends IOException {
        private static final long serialVersionUID=1L;
        Unavailable(String msg) {super(msg);}
    }

    private static String boundedLog(Path log) throws IOException {
        try (var input=Files.newInputStream(log)) {return new String(input.readNBytes(131072),StandardCharsets.UTF_8);}
    }

    private static int invoke(List<String> command,Path work,Path tmp,Path log,int seconds) throws Exception {
        var builder=new ProcessBuilder(command).directory(work.toFile()).redirectErrorStream(true).redirectOutput(log.toFile());
        var env=builder.environment();
        env.put("TMPDIR",tmp.toString());env.put("TEMP",tmp.toString());env.put("TMP",tmp.toString());
        env.put("PYTHONDONTWRITEBYTECODE","1");
        var process=builder.start(); process.getOutputStream().close();
        var children=new LinkedHashMap<Long,ProcessHandle>();
        long started=System.nanoTime();
        try {
            while (!process.waitFor(300,TimeUnit.MILLISECONDS)) {
                OwnedProcesses.descendants(process).forEach(p->children.put(p.pid(),p));
                if (TimeUnit.NANOSECONDS.toSeconds(System.nanoTime()-started)>=seconds)
                    throw new IOException("Original CellProfiler exceeded "+seconds+" seconds. Inspect "+log.getFileName()+" or increase --timeout-seconds.");
            }
            return process.exitValue();
        } finally {
            if (process.isAlive()) {
                OwnedProcesses.descendants(process).forEach(p->children.put(p.pid(),p));
                process.destroyForcibly();
            }
            for (var child:children.values()) if (child.isAlive()) child.destroyForcibly();
        }
    }
}
