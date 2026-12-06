/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;
import java.util.concurrent.CompletableFuture;
import com.google.gson.Gson;
import com.google.gson.JsonParser;

final class GgtreeOriginal {
    private GgtreeOriginal() {}
    static final String HELP = """
        ggtree render-original --tree FILE[.gz] [--tree-format auto|newick|nexus|beast]
          [--layout rectangular|slanted|circular|fan] [--open-angle DEGREES]
          [--ladderize true|false --right true|false --branch-length branch.length|none --root-position X]
          [--metadata TSV --tip-colour COLUMN --tip-label COLUMN] [--tip-labels true|false]
          [--heatmap TSV --offset X --width FRACTION] [--format pdf|png|svg]
          [--figure-width INCHES --figure-height INCHES --dpi N]
          [--rscript FILE --r-library DIR --timeout-seconds N] --out NEW
        Original ggtree 3.2.1 defaults to a rectangular phylogram. Supply a single local tree.
        Annotation rows are keyed by tip label, or by numeric node ID in a metadata column named node.
        """;
    static final Set<String> OPTIONS=Set.of("tree-format","layout","open-angle","format",
        "figure-width","figure-height","dpi","rscript","r-library","timeout-seconds");

    static Map<String,Object> run(Map<String,String> opts, Path stage, Path products) throws Exception {
        String op="render-original";
        var parameters=new LinkedHashMap<>(opts);
        for (String key:List.of("out","rscript","r-library","timeout-seconds")) parameters.remove(key);
        for (String key:List.of("tree","metadata","heatmap")) if(opts.containsKey(key))
            parameters.put(key,GgtreeCli.file(opts,key).toString());
        String layout=opts.getOrDefault("layout","rectangular");
        if (!Set.of("rectangular","slanted","circular","fan").contains(layout))
            throw new IllegalArgumentException("Unknown --layout "+layout);
        if (!Set.of("auto","newick","nexus","beast").contains(opts.getOrDefault("tree-format","auto")))
            throw new IllegalArgumentException("Unknown --tree-format");
        if (!Set.of("branch.length","none").contains(opts.getOrDefault("branch-length","branch.length")))
            throw new IllegalArgumentException("--branch-length must be branch.length or none");
        if (!Set.of("pdf","png","svg").contains(opts.getOrDefault("format","pdf")))
            throw new IllegalArgumentException("--format must be pdf, png or svg");
        for(String k:List.of("ladderize","right","tip-labels")) FollowupSupport.bool(opts,k,false);
        if(opts.containsKey("tip-label") && !FollowupSupport.bool(opts,"tip-labels",true))
            throw new IllegalArgumentException("--tip-label needs --tip-labels true");
        if((opts.containsKey("width") || opts.containsKey("offset")) && !opts.containsKey("heatmap"))
            throw new IllegalArgumentException("--width and --offset apply to --heatmap");
        for(String k:List.of("figure-width","figure-height","width")) if(FollowupSupport.number(opts,k,1)<=0)
            throw new IllegalArgumentException("--"+k+" must be positive");
        double angle=FollowupSupport.number(opts,"open-angle",0);
        if(opts.containsKey("open-angle") && (!layout.equals("fan") || angle<0 || angle>=360))
            throw new IllegalArgumentException("--open-angle requires a fan layout and a number in [0,360)");
        FollowupSupport.number(opts,"offset",0);
        FollowupSupport.number(opts,"root-position",0);
        FollowupSupport.integer(opts,"dpi",150,1,Integer.MAX_VALUE);
        Path library=null;
        if (opts.containsKey("r-library")) {
            library=Path.of(FollowupSupport.required(opts,"r-library")).toAbsolutePath().normalize();
            if (!Files.isDirectory(library)) throw new NoSuchFileException("--r-library directory "+library);
        }
        Path client=Files.createTempDirectory(stage.getParent(),".omicsmatic-ggtree-runtime-");
        try {
            Path script=client.resolve("original.R");
            try (var input=GgtreeOriginal.class.getResourceAsStream("/org/jlinalg/ggtree/original.R")) {
                if (input==null) throw new IOException("The packaged ggtree original.R worker is missing");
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
            catch (IOException e) { throw new NoSuchFileException("Install R and ggtree 3.2.1 or supply --rscript and --r-library. "+e.getMessage()); }
            try {
                if (timeout == 0) proc.waitFor();
                else if (!proc.waitFor(timeout,TimeUnit.SECONDS))
                    throw new IOException("Original ggtree exceeded --timeout-seconds " + timeout);
            } finally {
                if (proc.isAlive()) stopTree(proc);
            }
            if (proc.exitValue() != 0) {
                Path error = stage.resolve("runtime-error.txt");
                String reason = Files.isRegularFile(error) ? Files.readString(error).strip() : logTail(stage.resolve("runtime.log"));
                if (proc.exitValue() == 3) throw new NoSuchFileException(reason);
                throw new IOException("Original ggtree exited " + proc.exitValue() + ". " + reason);
            }
            Path result = stage.resolve("original-result.json");
            if (!Files.isRegularFile(result)) throw new IOException("Original ggtree ended without a verified result");
            var report = JsonParser.parseString(Files.readString(result)).getAsJsonObject();
            String format=opts.getOrDefault("format","pdf");
            Path figure=products.resolve("tree."+format);
            if (!report.has("packages") || !report.getAsJsonObject("packages").has("ggtree")
                    || !"3.2.1".equals(report.getAsJsonObject("packages").get("ggtree").getAsString()))
                throw new IOException("Original renderer did not report ggtree 3.2.1");
            if (!Files.isRegularFile(figure) || Files.size(figure)==0 || !report.has("figure_bytes")
                    || Files.size(figure)!=report.get("figure_bytes").getAsLong())
                throw new IOException("Original figure is missing, empty or incomplete");
            for (String table:List.of("nodes.tsv","tree-layers.tsv")) {
                Path generated=products.resolve(table);
                if (!Files.isRegularFile(generated) || Files.size(generated)==0)
                    throw new IOException("Original renderer did not produce "+table);
            }
            var warnings = new ArrayList<String>();
            if (report.has("warnings"))
                report.getAsJsonArray("warnings").forEach(value -> warnings.add(value.getAsString()));
            return Map.of("operation",op,"upstream_version","3.2.1","verified_result","original-result.json",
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
