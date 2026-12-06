/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.Gson;
import com.google.gson.JsonParser;
import java.io.IOException;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;

final class DeepRipeOriginal {
    private DeepRipeOriginal() { }

    static Map<String,Object> panels(Map<String,String> opts,Path products) throws IOException {
        try(var input=DeepRipeOriginal.class.getResourceAsStream("/org/jlinalg/deepripe/release.json")) {
            if(input==null) throw new IOException("Rebuild the JAR with the pinned DeepRiPe release manifest");
            var release=JsonParser.parseReader(new java.io.InputStreamReader(input,java.nio.charset.StandardCharsets.UTF_8)).getAsJsonObject();
            var panels=release.getAsJsonObject("panels");
            String selected=opts.get("panel");
            if(selected!=null && !panels.has(selected)) throw new IOException("Unknown panel "+selected+". Available panels: "+panels.keySet());
            int variants=0, outputs=0;
            try(var table=Files.newBufferedWriter(products.resolve("variants.tsv"));
                var models=Files.newBufferedWriter(products.resolve("models.tsv"));
                var ids=selected==null ? null : Files.newBufferedWriter(products.resolve("ids.tsv"))) {
                DeepRipeStudy.row(table,"panel","id","assembly","chromosome","position","strand","genome_ref",
                        "first_reported_allele","second_reported_allele");
                DeepRipeStudy.row(models,"panel","model","rbp","source_column_zero_based");
                if(ids!=null) DeepRipeStudy.row(ids,"id");
                for(String name:panels.keySet()) {
                    if(selected!=null && !name.equals(selected)) continue;
                    var panel=panels.getAsJsonObject(name);
                    String assembly=panel.get("assembly").getAsString();
                    for(var element:panel.getAsJsonArray("variants")) {
                        var variant=element.getAsJsonObject();
                        String id=variant.get("id").getAsString();
                        DeepRipeStudy.row(table,name,id,assembly,variant.get("chrom").getAsString(),variant.get("pos").getAsString(),
                                variant.get("strand").getAsString(),variant.get("genome_ref").getAsString(),
                                variant.get("allele1").getAsString(),variant.get("allele2").getAsString());
                        if(ids!=null) DeepRipeStudy.row(ids,id);
                        variants++;
                    }
                    for(var entry:panel.getAsJsonObject("models").entrySet()) for(var element:entry.getValue().getAsJsonArray()) {
                        var model=element.getAsJsonObject();
                        DeepRipeStudy.row(models,name,entry.getKey(),model.get("rbp").getAsString(),model.get("column").getAsString());
                        outputs++;
                    }
                }
            }
            return Map.of("variants",variants,"model_output_columns",outputs,"release",release.get("version").getAsString(),"warnings",List.of());
        }
    }

    static Map<String,Object> run(Map<String,String> opts,Path stage,Path products) throws Exception {
        var settings=new TreeMap<String,String>();
        settings.put("panel",FollowupSupport.required(opts,"panel"));
        if(opts.containsKey("ids")) settings.put("ids",DeepRipeCli.file(opts,"ids").toString());
        if(!opts.containsKey("runtime-dir")) throw new NoSuchFileException("Install the pinned DeepRiPe/Keras runtime and supply --runtime-dir");
        Path runtime=Path.of(opts.get("runtime-dir")).toAbsolutePath().normalize();
        if(!Files.isDirectory(runtime)) throw new NoSuchFileException("Restore --runtime-dir "+runtime);
        settings.put("runtime-dir",runtime.toString());
        String python=FollowupSupport.executable(opts.getOrDefault("python","python3"));
        int timeout=FollowupSupport.integer(opts,"timeout-seconds",0,0,Integer.MAX_VALUE);
        Path scratch=Files.createTempDirectory(stage.getParent(),".omicsmatic-deepripe-");
        try {
            for(String name:List.of("original.py","release.json")) {
                try(var stream=DeepRipeOriginal.class.getResourceAsStream("/org/jlinalg/deepripe/"+name)) {
                    if(stream==null) throw new IOException("Rebuild the application with the original DeepRiPe "+name);
                    Files.copy(stream,scratch.resolve(name));
                }
            }
            var request=Map.of("operation","predict-original","options",settings,"stage",stage.toString(),
                    "products",products.toString(),"scratch",scratch.toString(),"release",scratch.resolve("release.json").toString());
            Path job=scratch.resolve("job.json");
            Files.writeString(job,new Gson().toJson(request));
            var builder=new ProcessBuilder(python,"-B",scratch.resolve("original.py").toString(),job.toString());
            builder.directory(scratch.toFile()).redirectErrorStream(true).redirectOutput(stage.resolve("runtime.log").toFile());
            Process proc;
            try { proc=builder.start(); }
            catch(IOException missing) { throw new NoSuchFileException("Configure a Python 3 launcher with --python. "+missing.getMessage()); }
            try {
                if(timeout==0) proc.waitFor();
                else if(!proc.waitFor(timeout,TimeUnit.SECONDS)) throw new IOException("--timeout-seconds expired for the original DeepRiPe run");
            } finally {
                if(proc.isAlive()) {
                    var descendants=OwnedProcesses.descendants(proc).toList();
                    for(int i=descendants.size()-1;i>=0;i--) descendants.get(i).destroyForcibly();
                    proc.destroyForcibly();
                    if(!proc.waitFor(15,TimeUnit.SECONDS)) throw new IOException("Could not stop the original worker after timeout");
                }
            }
            if(proc.exitValue()!=0) {
                Path error=stage.resolve("runtime-error.txt");
                String why=Files.isRegularFile(error)?Files.readString(error).strip():"Inspect runtime.log";
                if(proc.exitValue()==3) throw new NoSuchFileException(why);
                throw new IOException(why);
            }
            Path receipt=stage.resolve("original-result.json");
            if(!Files.isRegularFile(receipt)) throw new IOException("Original DeepRiPe produced no verification receipt");
            var info=JsonParser.parseString(Files.readString(receipt)).getAsJsonObject();
            if(!"278402c27f74".equals(info.get("version").getAsString()) || !"predict-original".equals(info.get("operation").getAsString()))
                throw new IOException("Unexpected DeepRiPe version or operation");
            var declared=info.getAsJsonObject("products");
            var names=new TreeSet<String>();
            try(var files=Files.list(products)) {
                for(Path p:files.toList()) {
                    String name=p.getFileName().toString(); names.add(name);
                    if(!Files.isRegularFile(p,LinkOption.NOFOLLOW_LINKS) || !declared.has(name))
                        throw new IOException("Unexpected upstream product "+name);
                    var record=declared.getAsJsonObject(name);
                    if(Files.size(p)!=record.get("bytes").getAsLong() || !FollowupSupport.hash(p).equalsIgnoreCase(record.get("sha256").getAsString()))
                        throw new IOException("An original product changed: "+name);
                }
            }
            if(!names.equals(declared.keySet()) || !names.contains("predictions.tsv"))
                throw new IOException("Original prediction output is missing or incomplete");
            try(var data=Files.newBufferedReader(products.resolve("predictions.tsv"))) {
                if(data.readLine()==null || data.readLine()==null) throw new IOException("The original prediction table contains no data");
            }
            var warnings=new ArrayList<String>();
            if(info.has("warnings")) info.getAsJsonArray("warnings").forEach(w->warnings.add(w.getAsString()));
            return Map.of("release","278402c27f74","panel",settings.get("panel"),"original_receipt","original-result.json",
                    "verified_products",names,"warnings",warnings);
        } finally { FollowupSupport.removeTree(scratch); }
    }
}
