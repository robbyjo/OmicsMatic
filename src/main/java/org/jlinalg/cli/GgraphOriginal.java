/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;
import java.util.concurrent.CompletableFuture;
import com.google.gson.Gson;
import com.google.gson.JsonParser;

final class GgraphOriginal {
    private GgraphOriginal() {}

    static final String HELP = """
        ggraph render-original --nodes TSV --edges TSV --style arc|link|p032-fig3|p032-fig4|p100-fig4d
            [--layout linear|fr|manual] [--coordinates TSV] [--seed INT] [--format pdf|png|svg]
            [--width IN] [--height IN] [--dpi N] [--title TEXT] [--rscript EXE] [--r-library DIR]
            [--edge-width COL] [--edge-colour COL] [--edge-linetype COL] [--node-fill COL]
            [--node-size COL] [--node-label COL] [--node-font COL] [--node-label-size COL]
            [--timeout-seconds N] --out NEW
        """;
    static final Set<String> OPTIONS = Set.of("nodes","edges","style","layout","coordinates","seed","format",
        "width","height","dpi","title","edge-width","edge-colour","edge-linetype","node-fill","node-size",
        "node-label","node-font","node-label-size","rscript","r-library","timeout-seconds");

    static Map<String,Object> run(Map<String,String> opts, Path stage, Path products) throws Exception {
        String op="render-original";
        String style=FollowupSupport.required(opts,"style");
        if (!Set.of("arc","link","p032-fig3","p032-fig4","p100-fig4d").contains(style))
            throw new IllegalArgumentException("Choose arc, link, p032-fig3, p032-fig4 or p100-fig4d for --style");
        Set<String> mapped = switch (style) {
            case "arc","link" -> Set.of("node-label");
            case "p032-fig3" -> Set.of("edge-width","edge-colour","node-label","node-fill");
            case "p032-fig4" -> Set.of("edge-width","edge-colour","edge-linetype","node-label");
            default -> Set.of("edge-width","node-label","node-fill","node-size","node-font","node-label-size");
        };
        for (String key:opts.keySet()) {
            if ((key.startsWith("edge-") || key.startsWith("node-")) && !mapped.contains(key))
                throw new IllegalArgumentException("--"+key+" has no mapping in --style "+style);
        }
        var parameters = new LinkedHashMap<>(opts);
        for (String key : List.of("out","rscript","r-library","timeout-seconds")) parameters.remove(key);
        for (String key : List.of("nodes","edges")) parameters.put(key,GgraphCli.file(opts,key).toString());
        if (opts.containsKey("coordinates")) parameters.put("coordinates",GgraphCli.file(opts,"coordinates").toString());
        String layout=opts.getOrDefault("layout",Set.of("p100-fig4d","link").contains(style)?"fr":"linear");
        if (!Set.of("linear","fr","manual").contains(layout) || layout.equals("manual")!=opts.containsKey("coordinates"))
            throw new IllegalArgumentException("Use --layout manual with a --coordinates table, or choose linear or fr");
        if (!Set.of("pdf","png","svg").contains(opts.getOrDefault("format","pdf")))
            throw new IllegalArgumentException("--format must be pdf, png or svg");
        for (String name : List.of("width","height")) if (FollowupSupport.number(opts,name,10)<=0)
            throw new IllegalArgumentException("--"+name+" must be a positive measurement in inches");
        FollowupSupport.integer(opts,"dpi",150,1,Integer.MAX_VALUE);
        if (opts.containsKey("seed")) FollowupSupport.integer(opts,"seed",1,-Integer.MAX_VALUE,Integer.MAX_VALUE);
        Path library=null;
        if (opts.containsKey("r-library")) {
            library=Path.of(FollowupSupport.required(opts,"r-library")).toAbsolutePath().normalize();
            if (!Files.isDirectory(library)) throw new NoSuchFileException("--r-library directory "+library);
        }
        Path client=Files.createTempDirectory(stage.getParent(),".omicsmatic-ggraph-runtime-");
        try {
            Path script=client.resolve("original.R");
            try (var input=GgraphOriginal.class.getResourceAsStream("/org/jlinalg/ggraph/original.R")) {
                if (input==null) throw new IOException("The packaged ggraph original.R worker is missing");
                Files.copy(input,script);
            }
            var request = Map.of("operation",op,"options",parameters,"stage",stage.toString(),
                "products",products.toString(),"scratch",client.toString());
            Path job=client.resolve("job.json");
            Files.writeString(job,new Gson().toJson(request));
            int timeout=FollowupSupport.integer(opts,"timeout-seconds",0,0,Integer.MAX_VALUE);
            String exe=FollowupSupport.executable(opts.getOrDefault("rscript","Rscript"));
            ProcessBuilder builder=new ProcessBuilder(exe,"--vanilla",script.toString(),job.toString());
            if (library!=null) {
                String existing=builder.environment().get("R_LIBS");
                builder.environment().put("R_LIBS",library+(existing==null || existing.isEmpty() ? "" : java.io.File.pathSeparator+existing));
            }
            builder.directory(client.toFile()).redirectErrorStream(true).redirectOutput(stage.resolve("runtime.log").toFile());
            Process proc;
            try { proc=builder.start(); }
            catch (IOException e) { throw new NoSuchFileException("Install R and ggraph 2.1.0 or supply --rscript and --r-library. "+e.getMessage()); }
            try {
                if (timeout == 0) proc.waitFor();
                else if (!proc.waitFor(timeout,TimeUnit.SECONDS))
                    throw new IOException("Original ggraph exceeded --timeout-seconds " + timeout);
            } finally {
                if (proc.isAlive()) stopTree(proc);
            }
            if (proc.exitValue() != 0) {
                Path error = stage.resolve("runtime-error.txt");
                String reason = Files.isRegularFile(error) ? Files.readString(error).strip() : logTail(stage.resolve("runtime.log"));
                if (proc.exitValue() == 3) throw new NoSuchFileException(reason);
                throw new IOException("Original ggraph exited " + proc.exitValue() + ". " + reason);
            }
            Path result = stage.resolve("original-result.json");
            if (!Files.isRegularFile(result)) throw new IOException("Original ggraph ended without a verified result");
            var report = JsonParser.parseString(Files.readString(result)).getAsJsonObject();
            String format=opts.getOrDefault("format","pdf");
            Path figure=products.resolve("graph."+format);
            if (!report.has("packages") || !report.getAsJsonObject("packages").has("ggraph")
                    || !"2.1.0".equals(report.getAsJsonObject("packages").get("ggraph").getAsString()))
                throw new IOException("Original renderer did not report ggraph 2.1.0");
            if (!Files.isRegularFile(figure) || Files.size(figure)==0 || !report.has("figure_bytes")
                    || Files.size(figure)!=report.get("figure_bytes").getAsLong())
                throw new IOException("Original figure is missing, empty or incomplete");
            for (String table:List.of("layout.tsv","edge-paths.tsv","node-points.tsv","node-labels.tsv")) {
                Path generated=products.resolve(table);
                if (!Files.isRegularFile(generated) || Files.size(generated)==0)
                    throw new IOException("Original renderer did not produce "+table);
            }
            var warnings = new ArrayList<String>();
            if (report.has("warnings"))
                report.getAsJsonArray("warnings").forEach(value -> warnings.add(value.getAsString()));
            return Map.of("operation",op,"upstream_version","2.1.0","verified_result","original-result.json",
                "worker_sha256",FollowupSupport.hash(script),"warnings",warnings);
        } finally {
            try {
                FollowupSupport.removeTree(client);
            } catch (IOException failure) {
                throw new IOException("Could not remove private upstream workspace " + client
                    + ". Check whether a task still has it open before retiring it.", failure);
            }
        }
    }

    private static String logTail(Path log) throws IOException {
        try (var reader=new java.io.RandomAccessFile(log.toFile(),"r")) {
            int count=(int)Math.min(reader.length(),2048);
            if (count==0) return "Inspect runtime.log and verify the R installation.";
            reader.seek(reader.length()-count);
            byte[] bytes=new byte[count];
            reader.readFully(bytes);
            return new String(bytes,java.nio.charset.StandardCharsets.UTF_8).strip();
        }
    }

    private static void stopTree(Process process) throws Exception {
        List<ProcessHandle> children = process.descendants().toList();
        for (int i = children.size() - 1; i >= 0; i--) children.get(i).destroyForcibly();
        process.destroyForcibly();
        if (!process.waitFor(15, TimeUnit.SECONDS))
            throw new IOException("An original process did not stop after cancellation");
        var pending = children.stream().filter(ProcessHandle::isAlive).map(ProcessHandle::onExit)
            .toArray(CompletableFuture<?>[]::new);
        try {
            CompletableFuture.allOf(pending).get(15, TimeUnit.SECONDS);
        } catch (java.util.concurrent.TimeoutException e) {
            throw new IOException("An original subprocess did not exit after cancellation. Check the runtime log.", e);
        }
    }
}
