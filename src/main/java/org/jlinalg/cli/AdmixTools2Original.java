/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.*;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;

final class AdmixTools2Original {
    private AdmixTools2Original() {}
    static final String PIN="b9be65b5e62144c94467ac7868b754a6a00b0e68";
    static final Set<String> RESOURCES=Set.of("original.R","models.R","release.json");
    private static Set<String> requiredProducts(String op) {
        return switch(op){
            case "f2-original" -> Set.of("f2-blocks.rds","blocks.tsv","populations.tsv");
            case "qpadm-original" -> Set.of("result.rds","rankdrop.tsv","weights.tsv");
            case "qpwave-original" -> Set.of("result.rds","rankdrop.tsv");
            case "qpgraph-original" -> Set.of("result.rds","edges.tsv","score.tsv","f3.tsv");
            case "find-graphs-original" -> Set.of("result.rds","models.tsv","edges.tsv","best-graph.rds","best-edges.tsv");
            case "compare-graphs-original" -> Set.of("result.rds","paired-scores.tsv","comparison.tsv");
            default -> throw new IllegalArgumentException("Unknown original operation");
        };
    }

    static void verify(String op, JsonObject report,Path products) throws IOException {
        if(!op.equals(report.get("operation").getAsString()) || !PIN.equals(report.get("source_commit").getAsString()) ||
                !"2.0.0".equals(report.get("package_version").getAsString()))
            throw new IOException("Inconsistent original program or release identity");
        var inventory=report.getAsJsonObject("products");
        if(!inventory.keySet().containsAll(requiredProducts(op)))throw new IOException("Missing required original scientific result");
        Set<String> actual=new HashSet<>();
        try(var paths=Files.list(products)){
            for(Path path:paths.toList()){
                String name=path.getFileName().toString();
                if(!Files.isRegularFile(path,LinkOption.NOFOLLOW_LINKS) || !name.matches("[A-Za-z0-9_][A-Za-z0-9_.-]*\\.(tsv|rds)") ||
                        !inventory.has(name) || Files.size(path)==0)
                    throw new IOException("Incomplete or unexpected scientific product "+name);
                var expected=inventory.getAsJsonObject(name);
                if(Files.size(path)!=expected.get("bytes").getAsLong() || !FollowupSupport.hash(path).equals(expected.get("sha256").getAsString()))
                    throw new IOException("Original scientific output identity mismatch for "+name);
                actual.add(name);
            }
        }
        if(!actual.equals(inventory.keySet()))throw new IOException("Original output set differs from the runtime receipt");
    }

    static Map<String,Object> run(String op, Map<String,String> opts, Map<String,String> inputs,Path stage,Path products) throws Exception {
        Path client=Files.createTempDirectory("omicsmatic-admixtools2-");
        try {
            for(String name:RESOURCES)try(var stream=AdmixTools2Original.class.getResourceAsStream("/org/jlinalg/admixtools2/"+name)){
                if(stream==null)throw new IOException("Missing packaged R adapter resource "+name);
                Files.copy(stream,client.resolve(name));
            }
            var req=new LinkedHashMap<String,Object>();
            req.put("operation",op);req.put("options",inputs);req.put("stage",stage.toAbsolutePath().toString());
            req.put("products",products.toAbsolutePath().toString());req.put("client",client.toString());
            Path job=client.resolve("job.json");Files.writeString(job,new Gson().toJson(req));
            Path deployed=Path.of(System.getProperty("user.home"),".local","opt","omicsmatic","admixtools2","2.0.0","bin","Rscript");
            String selected=opts.getOrDefault("rscript",System.getenv().getOrDefault("ADMIXTOOLS2_RSCRIPT",Files.isExecutable(deployed)?deployed.toString():"Rscript"));
            var pb=new ProcessBuilder(FollowupSupport.executable(selected),"--vanilla",client.resolve("original.R").toString(),job.toString());
            pb.directory(client.toFile()).redirectErrorStream(true).redirectOutput(stage.resolve("runtime.log").toFile());
            if(opts.containsKey("r-library")) {
                Path lib=Path.of(opts.get("r-library")).toAbsolutePath().normalize();
                if(!Files.isDirectory(lib))throw new NoSuchFileException("Missing --r-library directory "+lib);
                String inherited=pb.environment().get("R_LIBS");
                pb.environment().put("R_LIBS",lib+(inherited==null?"":File.pathSeparator+inherited));
            }
            Process process;
            try{process=pb.start();}catch(IOException e){throw new NoSuchFileException("Cannot launch Rscript: "+e.getMessage());}
            try{
                process.getOutputStream().close();
                if(opts.containsKey("timeout-seconds") && !process.waitFor(Integer.parseInt(opts.get("timeout-seconds")),TimeUnit.SECONDS))
                    throw new IOException("Original R exceeded the requested timeout");
                int code=process.waitFor();if(code!=0){
                    Path error=stage.resolve("runtime-error.txt");
                    String text=Files.isRegularFile(error)?Files.readString(error).strip():"Original R exited "+code+"; inspect runtime.log";
                    if(code==3)throw new NoSuchFileException(text);throw new IOException(text);
                }
            }finally {
                if(process.isAlive()) {
                    List<ProcessHandle> descendants=OwnedProcesses.descendants(process).toList();
                    descendants.forEach(ProcessHandle::destroyForcibly);process.destroyForcibly();process.waitFor();
                    for(var child:descendants)if(child.isAlive())child.onExit().get(15,TimeUnit.SECONDS);
                }
            }
            Path result=stage.resolve("original-result.json");
            if(!Files.isRegularFile(result))throw new IOException("R returned without a scientific completion receipt");
            JsonObject report=JsonParser.parseString(Files.readString(result)).getAsJsonObject();
            verify(op,report,products);
            var warnings=new ArrayList<String>();
            report.getAsJsonArray("warnings").forEach(w->warnings.add(w.getAsString()));
            return Map.of("source_commit",PIN,"package_version","2.0.0","operation",op,"upstream_function",report.get("upstream_function").getAsString(),
                    "result","original-result.json","original_worker_sha256",FollowupSupport.hash(client.resolve("original.R")),"warnings",warnings);
        } finally {FollowupSupport.removeTree(client);}
    }
}
