/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.*;
import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;

/** Calls WOMtool or Cromwell on the selected paper-era Broad workflow. */
final class WarpExomeOriginal {
    static final class Missing extends IOException {
        private static final long serialVersionUID=1L;
        Missing(String why) { super(why); }
    }
    private final Map<String,String> opts;
    private final Map<String,Object> receipt;
    private final Path stage,work,products;
    private final WarpExomeSource source;
    private final Map<String,String> inputs=new LinkedHashMap<>();
    private final List<String> warnings=new ArrayList<>();
    private final List<List<String>> commands=new ArrayList<>();
    private final List<String> javaCommand=new ArrayList<>();
    private final int timeout;
    private final boolean validate;

    WarpExomeOriginal(Map<String,String> opts,Path stage,Path work,Path products,Map<String,Object> receipt,boolean validate) throws IOException {
        this.opts=opts;this.stage=stage;this.work=work;this.products=products;this.receipt=receipt;this.validate=validate;
        source=new WarpExomeSource(opts);
        timeout=FollowupSupport.integer(opts,"timeout-seconds",validate?300:0,0,Integer.MAX_VALUE);
        receipt.put("warp_release",source.release);receipt.put("source_commit",WarpExomeSource.COMMIT.get(source.release));
        receipt.put("source_archive_sha256",WarpExomeSource.HASH.get(source.release));receipt.put("entry",source.entry);
        receipt.put("engine_commands",commands);receipt.put("local_input_sha256",inputs);
    }

    private Path configured(String option,String env) throws IOException {
        String value=opts.getOrDefault(option,System.getenv(env));
        if (value==null || value.isBlank()) throw new Missing("Supply --"+option+" or set "+env+" to the installed JAR");
        Path path=Path.of(value).toAbsolutePath().normalize();
        if (!Files.isRegularFile(path)) throw new Missing("Cannot find --"+option+" "+path);
        return path;
    }

    Map<String,Object> run() throws Exception {
        Path wdl=source.unpack(work.resolve("wdl"));
        String engine=validate ? "womtool" : "cromwell";
        Path jar=configured(engine+"-jar",validate?"WARP_WOMTOOL_JAR":"WARP_CROMWELL_JAR");
        receipt.put("engine_jar_sha256",FollowupSupport.hash(jar));
        String defaultJava=Path.of(System.getProperty("java.home"),"bin",File.separatorChar=='\\'?"java.exe":"java").toString();
        javaCommand.add(FollowupSupport.executable(opts.getOrDefault("engine-java",defaultJava)));
        if (opts.containsKey("config")) {
            Path config=WarpExomeCli.input(opts,"config");inputs.put(config.toString(),FollowupSupport.hash(config));
            javaCommand.add("-Dconfig.file="+config);
        }
        if (!validate) {
            javaCommand.add("-Dsystem.abort-jobs-on-terminate=true");
        }
        javaCommand.add("-jar");javaCommand.add(jar.toString());
        Path bound=null;
        if (opts.containsKey("inputs") || !validate) {
            Path doc=WarpExomeCli.input(opts,"inputs");
            inputs.put(doc.toString(),FollowupSupport.hash(doc));
            bound=work.resolve("bound-inputs.json");
            WarpExomeData.write(bound,WarpExomeData.inputs(source,doc,inputs,warnings));
        }
        if (validate) {
            var args=new ArrayList<>(List.of("validate","-l"));
            if (bound!=null) args.addAll(List.of("-i",bound.toString()));
            args.add(wdl.toString()); invoke("validation",args);
            invoke("schema",List.of("inputs",wdl.toString()));
            // A parsable WOMtool template is a semantic check of the materialized import closure.
            var schema=WarpExomeData.object(stage.resolve("schema.stdout"));
            if (schema.isEmpty()) throw new IOException("WOMtool produced an empty input template");
            WarpExomeData.write(products.resolve("inputs.template.json"),schema);
        } else {
            var args=new ArrayList<>(List.of("run",wdl.toString(),"-i",bound.toString(),"-m",stage.resolve("cromwell-metadata.json").toString()));
            if (opts.containsKey("options")) {
                Path o=WarpExomeCli.input(opts,"options");inputs.put(o.toString(),FollowupSupport.hash(o));
                WarpExomeData.object(o); args.addAll(List.of("-o",o.toString()));
            }
            invoke("run",args);
            Path metadata=stage.resolve("cromwell-metadata.json");
            if (!Files.isRegularFile(metadata)) throw new IOException("Cromwell exited without writing workflow metadata");
            JsonObject data=WarpExomeData.object(metadata);
            if (!"Succeeded".equals(string(data,"status")) || !source.workflow.equals(string(data,"workflowName")) ||
                    !data.has("outputs") || !data.get("outputs").isJsonObject())
                throw new IOException("Cromwell did not report a successful "+source.workflow+" execution");
            var portable=WarpExomeData.outputs(source,work,products,data.getAsJsonObject("outputs"),warnings);
            WarpExomeData.write(products.resolve("outputs.json"),portable);
            receipt.put("workflow_id",string(data,"id"));receipt.put("declared_outputs",portable.size());
        }
        for (var e:inputs.entrySet()) if (!FollowupSupport.hash(Path.of(e.getKey())).equals(e.getValue()))
            throw new IOException("Input changed while the workflow was running: "+e.getKey());
        return Map.of("operation",validate?"WOMtool workflow validation":"Cromwell workflow execution",
                "workflow",source.workflow,"warnings",warnings);
    }

    private static String string(JsonObject o,String key) {
        return o.has(key) && o.get(key).isJsonPrimitive() ? o.get(key).getAsString() : "";
    }

    static String tail(Path file,int limit) throws IOException {
        if (!Files.isRegularFile(file)) return "";
        try (var in=new RandomAccessFile(file.toFile(),"r")) {
            byte[] b=new byte[(int)Math.min(limit,in.length())];
            in.seek(in.length()-b.length);in.readFully(b);
            return new String(b,StandardCharsets.UTF_8).strip();
        }
    }

    private void invoke(String label,List<String> args) throws Exception {
        var cmd=new ArrayList<>(javaCommand);cmd.addAll(args);commands.add(List.copyOf(cmd));
        Path stdout=stage.resolve(label+".stdout"),stderr=stage.resolve(label+".stderr");
        var pb=new ProcessBuilder(cmd).directory(work.toFile()).redirectOutput(stdout.toFile()).redirectError(stderr.toFile());
        Process child;
        try { child=pb.start(); } catch (IOException e) { throw new Missing("Cannot start engine JVM "+cmd.get(0)+". "+e.getMessage()); }
        try {
            child.getOutputStream().close();
            if (timeout>0 && !child.waitFor(timeout,TimeUnit.SECONDS))
                throw new IOException(label+" exceeded --timeout-seconds. Inspect the engine logs and backend jobs.");
            int code=child.waitFor();
            if (code!=0) {
                String msg=tail(stderr,8192)+"\n"+tail(stdout,8192);
                Path metadata=stage.resolve("cromwell-metadata.json");
                String details=diagnostics(metadata,work);
                if (!details.isBlank()) Files.writeString(stage.resolve("task-diagnostics.txt"),details);
                String text=(msg+"\n"+details).toLowerCase(Locale.ROOT);
                if (text.contains("docker: command not found") || text.contains("docker: not found") ||
                        text.contains("cannot connect to the docker daemon") || text.contains("unable to access jarfile") ||
                        text.contains("unsupportedclassversionerror") || text.contains("no such file or directory: docker") ||
                        text.contains("permission denied while trying to connect to the docker daemon") ||
                        text.contains("storage.objects.get") && (text.contains("permission") || text.contains("denied")))
                    throw new Missing("The workflow requires an available container backend, compatible engine JVM or read access to the named input. Check "+label+".stdout, "+label+".stderr and available task diagnostics");
                throw new IOException(label+" exited "+code+". Inspect "+label+".stdout, "+label+".stderr and available task diagnostics");
            }
        } finally {
            if (child.isAlive()) {
                var children=OwnedProcesses.descendants(child);
                child.destroy();
                if (!child.waitFor(10,TimeUnit.SECONDS)) child.destroyForcibly().onExit().join();
                children.forEach(handle->{ if (handle.isAlive()) handle.destroyForcibly(); });
            }
        }
    }

    static String diagnostics(Path metadata,Path work) throws IOException {
        if (!Files.isRegularFile(metadata)) return "";
        StringBuilder b=new StringBuilder();
        JsonObject data;
        try { data=WarpExomeData.object(metadata); }
        catch (RuntimeException | IOException malformed) { return "Cromwell did not finish its metadata: "+malformed.getMessage(); }
        if (data.has("failures")) b.append(data.get("failures")).append('\n');
        JsonObject calls=data.has("calls") && data.get("calls").isJsonObject() ? data.getAsJsonObject("calls") : null;
        if (calls!=null) for (var call:calls.entrySet()) if (call.getValue().isJsonArray()) {
            for (JsonElement element:call.getValue().getAsJsonArray()) {
                if (!element.isJsonObject()) continue;
                var task=element.getAsJsonObject();
                if ("Failed".equals(string(task,"executionStatus")) || task.has("failures")) {
                    b.append(call.getKey()).append(": ").append(task.get("failures")).append('\n');
                    String err=string(task,"stderr");
                    if (!err.isBlank() && !WarpExomeData.remote(err)) {
                        Path local=Path.of(err);
                        if (local.isAbsolute() && local.normalize().startsWith(work))
                            b.append(tail(local,32768)).append('\n');
                    }
                }
            }
        }
        return b.toString();
    }
}
