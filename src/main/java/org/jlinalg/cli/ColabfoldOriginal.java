/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.*;
import java.io.IOException;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;

/** Local invocation of the pinned ColabFold worker. */
final class ColabfoldOriginal {
    private ColabfoldOriginal() { }

    static Map<String,Object> run(String op,Map<String,String> options,Path stage,Path products) throws Exception {
        var params=new TreeMap<>(options);
        for(String key:List.of("out","python","timeout-seconds")) params.remove(key);
        String target=FollowupSupport.required(options,"target");
        if(!Set.of("JAG1","NOTCH2","APOB","JAG1-NOTCH2").contains(target)) throw new IOException("Unknown reference study target "+target);
        checkSettings(op, options);
        String input=op.equals("predict-original")?"msa":"pdb";
        params.put(input,ColabfoldCli.file(options,input).toString());
        if(!params.containsKey("runtime-dir")) throw new NoSuchFileException("Install the original ColabFold 1.5.5 runtime and supply --runtime-dir");
        params.put("runtime-dir",directory(options,"runtime-dir").toString());
        if(op.equals("predict-original")) {
            if(!params.containsKey("data")) throw new NoSuchFileException("Restore the original AlphaFold model weights and supply --data");
            params.put("data",directory(options,"data").toString());
        }
        Path work=Files.createTempDirectory(stage.getParent(),".omicsmatic-colabfold-");
        try {
            for(String name:List.of("original.py","release.json")) {
                try(var in=ColabfoldOriginal.class.getResourceAsStream("/org/jlinalg/colabfold/"+name)) {
                    if(in==null) throw new IOException("Rebuild the application with the packaged ColabFold "+name);
                    Files.copy(in,work.resolve(name));
                }
            }
            var request=Map.of("operation",op,"options",params,"stage",stage.toString(),"products",products.toString(),
                    "release",work.resolve("release.json").toString(),"scratch",work.toString());
            Path job=work.resolve("job.json"); Files.writeString(job,new Gson().toJson(request));
            String python=FollowupSupport.executable(options.getOrDefault("python","python3"));
            int timeout=FollowupSupport.integer(options,"timeout-seconds",0,0,Integer.MAX_VALUE);
            var builder=new ProcessBuilder(python,"-B",work.resolve("original.py").toString(),job.toString());
            builder.directory(work.toFile()).redirectErrorStream(true).redirectOutput(stage.resolve("runtime.log").toFile());
            Process proc;
            try { proc=builder.start(); }
            catch(IOException e) { throw new NoSuchFileException("Set --python to an available Python 3 executable: "+e.getMessage()); }
            try {
                if(timeout==0) proc.waitFor();
                else if(!proc.waitFor(timeout,TimeUnit.SECONDS)) throw new IOException("Original ColabFold exceeded --timeout-seconds "+timeout);
            } finally {
                if(proc.isAlive()) {
                    var children=OwnedProcesses.descendants(proc).toList();
                    for(int i=children.size()-1;i>=0;i--) children.get(i).destroyForcibly();
                    proc.destroyForcibly();
                    if(!proc.waitFor(15,TimeUnit.SECONDS)) throw new IOException("Could not stop the timed-out ColabFold worker");
                }
            }
            if(proc.exitValue()!=0) {
                Path error=stage.resolve("runtime-error.txt");
                String reason=Files.exists(error)?Files.readString(error).strip():"Inspect runtime.log";
                if(proc.exitValue()==3) throw new NoSuchFileException(reason);
                throw new IOException("ColabFold exited "+proc.exitValue()+". "+reason);
            }
            Path json=stage.resolve("original-result.json");
            if(!Files.isRegularFile(json)) throw new IOException("Original ColabFold returned no verified result");
            var result=JsonParser.parseString(Files.readString(json)).getAsJsonObject();
            if(!"1.5.5".equals(result.get("version").getAsString()) || !op.equals(result.get("operation").getAsString()))
                throw new IOException("Unexpected original software release or operation");
            var artifacts=result.getAsJsonObject("products");
            Set<String> actual=new TreeSet<>();
            try(var paths=Files.list(products)) {
                for(Path p:paths.toList()) {
                    String name=p.getFileName().toString(); actual.add(name);
                    if(!Files.isRegularFile(p,LinkOption.NOFOLLOW_LINKS) || !artifacts.has(name))
                        throw new IOException("Unverified upstream product "+name);
                    var meta=artifacts.getAsJsonObject(name);
                    if(meta.get("bytes").getAsLong()!=Files.size(p) || !FollowupSupport.hash(p).equalsIgnoreCase(meta.get("sha256").getAsString()))
                        throw new IOException("Changed or incomplete original product "+name);
                }
            }
            if(!actual.equals(artifacts.keySet()) || actual.stream().noneMatch(n->n.endsWith(".pdb")))
                throw new IOException("Original ColabFold returned no verified structure or an incomplete manifest");
            if(op.equals("predict-original") && actual.stream().noneMatch(n->n.contains("_scores_") && n.endsWith(".json")))
                throw new IOException("A prediction requires the original model scores");
            var warnings=new ArrayList<String>();
            if(result.has("warnings")) result.getAsJsonArray("warnings").forEach(w->warnings.add(w.getAsString()));
            return Map.of("version","1.5.5","operation",op,"products",actual,"worker_sha256",FollowupSupport.hash(work.resolve("original.py")),
                    "verified_result","original-result.json","warnings",warnings);
        } finally { FollowupSupport.removeTree(work); }
    }

    private static void checkSettings(String operation, Map<String,String> options) {
        if (operation.equals("predict-original")) {
            String model = options.getOrDefault("model-type", "auto");
            if (!Set.of("auto", "alphafold2_ptm", "alphafold2_multimer_v3").contains(model)) {
                throw new IllegalArgumentException("Unknown --model-type " + model);
            }
            FollowupSupport.integer(options, "num-models", 5, 1, 5);
            FollowupSupport.integer(options, "num-seeds", 1, 1, Integer.MAX_VALUE);
            FollowupSupport.integer(options, "num-recycle", 0, 0, Integer.MAX_VALUE);
            FollowupSupport.integer(options, "num-relax", 0, 0, Integer.MAX_VALUE);
            if (options.containsKey("max-msa")) {
                String[] limits = options.get("max-msa").split(":", -1);
                try {
                    if (limits.length == 2 && Integer.parseInt(limits[0]) > 0
                            && Integer.parseInt(limits[1]) >= 0) return;
                } catch (NumberFormatException invalid) {
                    // Use the same actionable diagnostic for invalid values and malformed pairs.
                }
                throw new IllegalArgumentException("--max-msa requires CLUSTERS:EXTRA with a positive cluster count and a nonnegative extra count");
            }
        } else {
            FollowupSupport.integer(options, "max-iterations", 2000, 0, Integer.MAX_VALUE);
            FollowupSupport.integer(options, "max-outer-iterations", 3, 1, Integer.MAX_VALUE);
            for (String key : List.of("tolerance", "stiffness")) {
                if (FollowupSupport.number(options, key, 0) < 0) {
                    throw new IllegalArgumentException("--" + key + " must be finite and nonnegative");
                }
            }
        }
    }

    private static Path directory(Map<String,String> options,String key) throws IOException {
        Path path=Path.of(FollowupSupport.required(options,key)).toAbsolutePath().normalize();
        if(!Files.isDirectory(path)) throw new NoSuchFileException("Restore --"+key+" "+path);
        return path;
    }
}
