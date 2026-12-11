/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.JsonObject;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.NoSuchFileException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.Set;

/** Runs the released Mondrian workflows with Cromwell and retains their declared file outputs. */
final class MondrianUpstream {
    private static final String HELP = """
            mondrian run --workflow alignment|breakpoint --inputs WDL.json --out NEW
              --source-dir MONDRIAN_CHECKOUT --cromwell CROMWELL.jar
              [--imports IMPORTS.zip] [--backend-config CROMWELL.conf] [--options OPTIONS.json] [--java JAVA]
            The source directory contains mondrian/alignment.wdl and mondrian/breakpoint_calling_destruct.wdl.
            Supply the complete imported WDL tree or its release imports ZIP. Inputs resolve relative to WDL.json.
            Set MONDRIAN_HOME and CROMWELL_JAR to use installed defaults. Choose a backend with the required
            container tools, images and file access. Read products/outputs.json for the portable result paths.
            """;
    private static final List<String> ALIGNMENT = List.of("bam","bai","tdf","contaminated_bam","contaminated_bai",
            "contaminated_tdf","control_bam","control_bai","control_tdf","metrics","metrics_yaml",
            "gc_metrics","gc_metrics_yaml","tarfile","metadata");
    private static final List<String> BREAKPOINT = List.of("destruct_outfile","destruct_library_outfile",
            "destruct_read_outfile","breakpoint_vcf","breakpoint_vcf_tbi","metadata_output");

    private MondrianUpstream() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 1 || (args.length == 2 && Set.of("--help","-h","help").contains(args[1]))) {
            out.print(HELP);
            return 0;
        }
        try {
            var opts = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),
                    Set.of("workflow","inputs","source-dir","cromwell","out","imports","options","backend-config","java"));
            FollowupSupport.required(opts,"out");
            int[] code = {0};
            FollowupSupport.externalTransaction(opts,"mondrian-run",(stage,manifest) -> {
                Path work = Files.createDirectory(stage.resolve("work"));
                String diagnostic = null;
                var warnings = new ArrayList<String>();
                try {
                    execute(opts,stage,work,manifest,warnings);
                } catch (NoSuchFileException missing) {
                    code[0]=3;
                    diagnostic="SKIP3. "+missing.getMessage()+". Restore the named input or install the required runtime and retry in a new directory.";
                } catch (Exception failure) {
                    code[0]=2;
                    diagnostic="FAIL2. "+failure.getMessage()+". Check cromwell.stdout, cromwell.stderr and available task-diagnostics.txt, then retry in a new directory.";
                } finally {
                    WarpExomeCli.remove(work);
                }
                if (diagnostic!=null) {
                    warnings.add(diagnostic);
                    err.println(diagnostic);
                }
                String state=code[0]==3?"skipped":code[0]==2?"failed":warnings.isEmpty()?"completed":"completed-with-warnings";
                manifest.put("analysis_status",state);
                var status=new JsonObject();
                status.addProperty("status",state);
                status.addProperty("exit_code",code[0]);
                WarpExomeData.write(stage.resolve("analysis-status.json"),status);
                if (!warnings.isEmpty()) Files.writeString(stage.resolve("WARNINGS.md"),
                        "# Mondrian workflow diagnostics\n\n"+String.join("\n\n",warnings)+"\n");
            });
            if (code[0]==0) out.println("Mondrian completed. See products/outputs.json.");
            return code[0];
        } catch (Exception failure) {
            err.println("FAIL2. "+failure.getMessage()+". Run mondrian run --help.");
            return 2;
        }
    }

    private static Path file(String name,String option) throws IOException {
        if (name==null || name.isBlank()) throw new NoSuchFileException("Supply --"+option);
        Path path=Path.of(name).toAbsolutePath().normalize();
        if (!Files.isRegularFile(path)) throw new NoSuchFileException("--"+option+" "+path);
        return path;
    }

    private static void execute(Map<String,String> opts,Path stage,Path work,Map<String,Object> manifest,
                                List<String> warnings) throws Exception {
        String workflow=FollowupSupport.required(opts,"workflow");
        if (!Set.of("breakpoint","alignment").contains(workflow)) throw new IOException("Choose --workflow alignment or breakpoint");
        boolean alignment=workflow.equals("alignment");
        String name=alignment?"AlignmentWorkflow":"DestructWorkflow";
        String sourceDir=opts.getOrDefault("source-dir",System.getenv("MONDRIAN_HOME"));
        if (sourceDir==null || sourceDir.isBlank()) throw new NoSuchFileException("Supply --source-dir or set MONDRIAN_HOME to a Mondrian checkout");
        String relative="mondrian/"+(alignment?"alignment.wdl":"breakpoint_calling_destruct.wdl");
        Path entry=file(Path.of(sourceDir).resolve(relative).toString(),"source-dir");
        if (!opts.containsKey("imports")) {
            for (String line : Files.readAllLines(entry)) {
                var imported = java.util.regex.Pattern.compile("^\\s*import\\s+\"([^\"]+)\"").matcher(line);
                if (imported.find() && !imported.group(1).contains("://")
                        && !Files.isRegularFile(entry.getParent().resolve(imported.group(1))))
                    throw new NoSuchFileException("Missing WDL import " + imported.group(1)
                            + ". Run restore_wdls.py or supply the release --imports ZIP");
            }
        }
        Path jar=file(opts.getOrDefault("cromwell",System.getenv("CROMWELL_JAR")),"cromwell");
        Path inputs=file(opts.get("inputs"),"inputs");
        Path bound=work.resolve("bound-inputs.json");
        WarpExomeData.write(bound,MondrianNativeManifest.bind(inputs,name));
        var recorded=new LinkedHashMap<String,String>();
        recorded.put("entry_wdl",FollowupSupport.hash(entry));
        recorded.put("cromwell_jar",FollowupSupport.hash(jar));
        recorded.put("inputs",FollowupSupport.hash(inputs));
        String testedEntry = alignment ? "629dd1bfd3822e64a1d4aa5f125b590b6a399a1117bcb011817de86a0edac46b"
                : "5a95006d6ae11aba580ec234d0b6431667f07a3abdaef6e3aca68a519712cec2";
        if (!testedEntry.equals(recorded.get("entry_wdl")))
            warnings.add("The entry WDL differs from the tested Mondrian v0.0.93 release. Verify its declared inputs and outputs.");
        manifest.put("runtime_inputs_sha256",recorded);
        manifest.put("workflow_name",name);
        manifest.put("workflow_entry",relative);
        String defaultJava=Path.of(System.getProperty("java.home"),"bin",
                System.getProperty("os.name").toLowerCase(Locale.ROOT).contains("windows")?"java.exe":"java").toString();
        var command=new ArrayList<String>();
        command.add(FollowupSupport.executable(opts.getOrDefault("java",defaultJava)));
        if (opts.containsKey("backend-config")) {
            Path conf=file(opts.get("backend-config"),"backend-config");
            command.add("-Dconfig.file="+conf);
            recorded.put("backend-config",FollowupSupport.hash(conf));
        }
        command.addAll(List.of("-Dsystem.abort-jobs-on-terminate=true","-jar",jar.toString(),"run",entry.toString(),
                "-i",bound.toString(),"-m",stage.resolve("cromwell-metadata.json").toString()));
        for (String option:List.of("options","imports")) if (opts.containsKey(option)) {
            Path path=file(opts.get(option),option);
            if (option.equals("options")) WarpExomeData.object(path);
            command.addAll(List.of(option.equals("options")?"-o":"--imports",path.toString()));
            recorded.put(option,FollowupSupport.hash(path));
        }
        Path stdout=stage.resolve("cromwell.stdout"),stderr=stage.resolve("cromwell.stderr");
        Process child;
        try {
            child=new ProcessBuilder(command).directory(work.toFile()).redirectOutput(stdout.toFile())
                    .redirectError(stderr.toFile()).start();
        } catch (IOException e) {
            throw new NoSuchFileException("Could not start the Cromwell JVM. Set --java to an installed Java executable. "+e.getMessage());
        }
        int exit;
        try {
            child.getOutputStream().close();
            exit=child.waitFor();
        } finally {
            if (child.isAlive()) {
                var children=OwnedProcesses.descendants(child).toList();
                child.destroy();
                children.forEach(p->{if (p.isAlive()) p.destroy();});
                if (!child.waitFor(10,java.util.concurrent.TimeUnit.SECONDS)) child.destroyForcibly().onExit().join();
                children.forEach(p->{if (p.isAlive()) p.destroyForcibly();});
            }
        }
        manifest.put("cromwell_exit_code",exit);
        Path metadata=stage.resolve("cromwell-metadata.json");
        if (exit!=0) {
            String diagnostic=WarpExomeOriginal.diagnostics(metadata,work);
            if (!diagnostic.isBlank()) Files.writeString(stage.resolve("task-diagnostics.txt"),diagnostic);
            String logs=(diagnostic+"\n"+WarpExomeOriginal.tail(stderr,12000)+"\n"+WarpExomeOriginal.tail(stdout,12000)).toLowerCase(Locale.ROOT);
            if (logs.contains("docker: command not found") || logs.contains("docker: not found") ||
                    logs.contains("cannot connect to the docker daemon") || logs.contains("unsupportedclassversionerror") ||
                    logs.contains("singularity: command not found") || logs.contains("apptainer: command not found"))
                throw new NoSuchFileException("Cromwell needs a compatible JVM and configured container backend. Inspect the engine logs");
            throw new IOException("Original Cromwell workflow exited "+exit);
        }
        if (!Files.isRegularFile(metadata)) throw new IOException("Original engine omitted cromwell-metadata.json");
        JsonObject data=WarpExomeData.object(metadata);
        if (!data.has("status") || !"Succeeded".equals(data.get("status").getAsString()) ||
                !data.has("workflowName") || !name.equals(data.get("workflowName").getAsString()) ||
                !data.has("outputs") || !data.get("outputs").isJsonObject())
            throw new IOException("Cromwell did not report successful "+name+" outputs");
        var spec=new JsonObject();
        for (String output:alignment?ALIGNMENT:BREAKPOINT) spec.addProperty(output,"File");
        Path products=Files.createDirectory(stage.resolve("products"));
        try {
            JsonObject portable=WarpExomeData.outputs(name,spec,work,products,data.getAsJsonObject("outputs"),warnings);
            WarpExomeData.write(products.resolve("outputs.json"),portable);
            manifest.put("published_outputs",portable.size());
        } catch (Exception incomplete) {
            WarpExomeCli.remove(products);
            throw incomplete;
        }
    }
}
