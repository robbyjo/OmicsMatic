/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.LinkOption;
import java.nio.file.Path;
import java.nio.file.StandardOpenOption;
import java.util.ArrayList;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.TreeMap;
import static org.jlinalg.cli.NextflowFiles.*;

/** Whole captured input populations and explicit original model settings. */
final class GctbWorkflowData {
    private GctbWorkflowData() { }
    record Limits(long member,long total,long files,long timeout,long memory,int snps,long cells,long records,int line) {
        Map<String,Object> process(){return GctbWorkflowRuntime.processLimits(member,total,files,timeout);}
    }
    record Request(Path runtime,String model,String format,Path ld,Path summary,Path originalSummary,Path annotation,
                   int chain,int burn,int thin,int seed,int threads,List<String> pi,List<String> gamma,
                   boolean unscale,boolean robust,boolean allowRestart,boolean allowNumericCoercions,Limits limits) {
        boolean effectiveUnscale(){return unscale||model.equals("S");}
    }
    static Path path(Object value)throws IOException {
        Path p=Path.of(text(value));
        if(!p.isAbsolute()||!p.normalize().equals(p))throw new IOException("Canonical absolute GCTB path required; no path repair");return p;
    }
    private static boolean bool(Object value)throws IOException {
        if(!(value instanceof Boolean b))throw new IOException("Explicit JSON boolean required");return b;
    }
    private static List<String> vector(Object value,boolean probability)throws IOException {
        if(value==null)return null;var values=list(value);
        if(values.isEmpty()||values.size()>64)throw new IOException("Explicit original prior vector needs1..64 components");
        var result=new ArrayList<String>();
        for(Object item:values){
            if(!(item instanceof Number))throw new IOException("Finite numeric original prior components required");
            double v=((Number)item).doubleValue();if(!Double.isFinite(v)||v<0||probability&&v>1)throw new IOException("Original prior numeric domain differs");
            result.add(item.toString());
        }
        return List.copyOf(result);
    }
    static Request request(Path file)throws IOException {
        return request(json(file,4_194_304));
    }
    static Request request(Object raw)throws IOException {
        var r=object(raw);
        keys(r,"schema_version","runtime_binding","model","ld_format","ld_reference","gwas_summary","original_gwas_summary","annotation_file",
            "chain_length","burnin","thin","seed","threads","pi","gamma","unscale_genotype","robust",
            "allow_original_restart","allow_source_exclusions","allow_original_numeric_coercions","chains","limits");
        integer(r.get("schema_version"),1,1);String model=text(r.get("model")),format=text(r.get("ld_format"));
        if(!model.equals("R")||!format.equals("eigen"))
            throw new GctbWorkflowRuntime.Unavailable("Only the complete original R-eigen single-chain workflow is currently qualified. RC, S and sparse workflows remain pending; no model/LD substitution.");
        if(integer(r.get("chains"),1,100)!=1)throw new GctbWorkflowRuntime.Unavailable("Multiple-chain output audit is not yet available in this selected workflow; retain the dependent skip rather than changing the requested model");
        int chain=(int)integer(r.get("chain_length"),1,Integer.MAX_VALUE),burn=(int)integer(r.get("burnin"),0,Integer.MAX_VALUE),thin=(int)integer(r.get("thin"),1,Integer.MAX_VALUE);
        if(burn>=chain||chain%thin!=0||(long)chain/thin-(burn+(long)thin-1)/thin<2)
            throw new IOException("Original MCMC shape needs chainLength>burnin, chain divisible by thin and at least two actual retained samples; no rounding or chain reduction");
        int seed=(int)integer(r.get("seed"),1,Integer.MAX_VALUE),threads=(int)integer(r.get("threads"),1,1024);
        if(threads!=1)throw new GctbWorkflowRuntime.Unavailable("The selected reproducible R-eigen profile requires one original thread; requested multi-thread work is skipped without changing its settings");
        boolean robust=bool(r.get("robust")),restart=bool(r.get("allow_original_restart"));
        if(!robust&&!restart)throw new GctbWorkflowRuntime.Unavailable("Original nonrobust mode can automatically restart using its robust parameterisation; explicitly allow that original behavior or select an appropriate supported profile");
        if(!bool(r.get("allow_source_exclusions")))throw new GctbWorkflowRuntime.Unavailable("Original LD/summary matching and source filters require explicit review and permission; the adapter never repairs or re-includes excluded SNPs");
        if(r.get("pi")!=null||r.get("gamma")!=null||robust||bool(r.get("unscale_genotype")))
            throw new GctbWorkflowRuntime.Unavailable("Prior overrides, explicit robust and unscaled-genotype profiles require separate qualification; requested settings are not dropped");
        List<String> pi=null,gamma=null;
        if(model.equals("S")){
            if(pi!=null&&pi.size()!=1||gamma!=null)throw new IOException("SBayesS uses its scalar original pi and no R-mixture gamma vector");
        }else if((pi==null)!=(gamma==null)||pi!=null&&(pi.size()<2||pi.size()!=gamma.size()||Double.parseDouble(gamma.get(0))!=0))
            throw new IOException("Original R/RC prior overrides need matching pi/gamma vectors with an explicit first zero-variance component; no inferred mixture");
        var l=object(r.get("limits"));keys(l,"maximum_member_bytes","maximum_output_bytes","maximum_files","timeout_seconds","memory_bytes",
            "maximum_snps","maximum_matrix_cells","maximum_sparse_records","maximum_line_characters");
        var limits=new Limits(integer(l.get("maximum_member_bytes"),1024,1L<<50),integer(l.get("maximum_output_bytes"),1024,1L<<52),
            integer(l.get("maximum_files"),1,1_000_000),integer(l.get("timeout_seconds"),1,604800),integer(l.get("memory_bytes"),536870912L,1L<<50),
            (int)integer(l.get("maximum_snps"),1,Integer.MAX_VALUE),integer(l.get("maximum_matrix_cells"),1,Long.MAX_VALUE),
            integer(l.get("maximum_sparse_records"),0,1L<<48),(int)integer(l.get("maximum_line_characters"),64,67_108_864));
        Path annotation=r.get("annotation_file")==null?null:path(r.get("annotation_file"));
        if(model.equals("RC")!=(annotation!=null))throw new IOException("Exactly the original RC profile requires a supplied complete annotation file");
        return new Request(path(r.get("runtime_binding")),model,format,path(r.get("ld_reference")),path(r.get("gwas_summary")),r.get("original_gwas_summary")==null?null:path(r.get("original_gwas_summary")),annotation,
            chain,burn,thin,seed,threads,pi,gamma,bool(r.get("unscale_genotype")),robust,restart,bool(r.get("allow_original_numeric_coercions")),limits);
    }
    static void copy(Path source,Path destination,long maximum)throws IOException {
        Pin before=pin(source,maximum,()->{});long count=0;
        try(var input=Files.newInputStream(source,LinkOption.NOFOLLOW_LINKS);var output=Files.newOutputStream(destination,StandardOpenOption.CREATE_NEW,StandardOpenOption.WRITE)){
            byte[] buffer=new byte[65536];
            for(int n=input.read(buffer);n>=0;n=input.read(buffer)){
                if(Thread.currentThread().isInterrupted())throw new IOException("Whole GCTB input capture interrupted");
                count=Math.addExact(count,n);if(count>maximum||count>before.bytes())throw new IOException("Original input grew or exceeded its complete byte capacity during capture");output.write(buffer,0,n);
            }
        }
        if(!before.equals(pin(source,maximum,()->{}))||!before.equals(pin(destination,maximum,()->{})))throw new IOException("Complete original input changed during capture: "+source);
    }
    static Map<String,Object> capture(Request r,Path root)throws IOException {
        Files.createDirectory(root.resolve("inputs"));Files.createDirectory(root.resolve("inputs/ld"));
        var manifest=new TreeMap<String,Object>();long[] capacity={0,0};
        captureFile(r.summary(),root,"inputs/summary.ma",r.limits(),manifest,capacity);
        if(r.originalSummary()!=null)captureFile(r.originalSummary(),root,"inputs/original-summary.ma",r.limits(),manifest,capacity);
        if(r.annotation()!=null)captureFile(r.annotation(),root,"inputs/annotations.tsv",r.limits(),manifest,capacity);
        if(r.format().equals("sparse")){
            for(String suffix:List.of(".info",".bin"))captureFile(Path.of(r.ld()+suffix),root,"inputs/ld/reference.ldm.sparse"+suffix,r.limits(),manifest,capacity);
        }else{
            directory(r.ld());
            Files.walkFileTree(r.ld(),new java.nio.file.SimpleFileVisitor<Path>(){
                @Override public java.nio.file.FileVisitResult preVisitDirectory(Path dir,java.nio.file.attribute.BasicFileAttributes attributes)throws IOException {
                    directory(dir);Path relative=r.ld().relativize(dir);if(!relative.toString().isEmpty())Files.createDirectory(root.resolve("inputs/ld").resolve(relative));
                    return java.nio.file.FileVisitResult.CONTINUE;
                }
                @Override public java.nio.file.FileVisitResult visitFile(Path file,java.nio.file.attribute.BasicFileAttributes attributes)throws IOException {
                    captureFile(file,root,"inputs/ld/"+r.ld().relativize(file).toString().replace('\\','/'),r.limits(),manifest,capacity);
                    if(manifest.size()>r.limits().files())throw new IOException("Complete LD input file capacity exceeded");
                    return java.nio.file.FileVisitResult.CONTINUE;
                }
            });
        }
        if(manifest.size()>r.limits().files())throw new IOException("Complete input file capacity exceeded");
        writeJson(root.resolve("CAPTURED-INPUTS.json"),manifest);ScenicWorkflowProcess.footprint(root,r.limits().process());return manifest;
    }
    private static void captureFile(Path source,Path root,String relative,Limits limits,Map<String,Object> manifest,long[] capacity)throws IOException {
        Path destination=root.resolve(relative);if(source.startsWith(root)||root.startsWith(source))throw new IOException("NEW GCTB output must be disjoint from all original inputs");
        capacity[0]=Math.addExact(capacity[0],Files.size(source));capacity[1]++;
        if(capacity[0]>limits.total()||capacity[1]>limits.files())throw new IOException("Whole input byte/file capacity exceeded before capture; no prefix admitted");
        copy(source,destination,limits.member());manifest.put(relative,Map.of("original",source.toString(),"pin",pin(destination,limits.member(),()->{})));
    }
    static void inputsUnchanged(Path root,Request r)throws IOException {
        var manifest=object(json(root.resolve("CAPTURED-INPUTS.json"),67_108_864));
        var names=new java.util.TreeSet<String>();
        try(var paths=Files.walk(root.resolve("inputs"))){for(Path file:paths.filter(p->Files.isRegularFile(p,LinkOption.NOFOLLOW_LINKS)).toList())names.add(root.relativize(file).toString().replace('\\','/'));}
        if(!names.equals(manifest.keySet()))throw new IOException("Complete captured input population changed");
        for(var entry:manifest.entrySet()){
            String name=text(entry.getKey());var expected=object(entry.getValue());
            if(!GctbWorkflowRuntime.fingerprint(expected.get("pin")).equals(pin(root.resolve(name),r.limits().member(),()->{})))throw new IOException("Captured original input changed: "+name);
        }
    }
    static List<String> arguments(Request r){
        var args=new ArrayList<String>(List.of("--sbayes",r.model(),"--gwas-summary","../../inputs/summary.ma",
            r.format().equals("sparse")?"--ldm":"--ldm-eigen",r.format().equals("sparse")?"../../inputs/ld/reference.ldm.sparse":"../../inputs/ld",
            "--chain-length",Integer.toString(r.chain()),"--burn-in",Integer.toString(r.burn()),"--thin",Integer.toString(r.thin()),
            "--seed",Integer.toString(r.seed()),"--thread",Integer.toString(r.threads()),"--out","result"));
        if(r.annotation()!=null)args.addAll(List.of("--annot","../../inputs/annotations.tsv"));
        if(r.pi()!=null)args.addAll(List.of("--pi",String.join(",",r.pi())));
        if(r.gamma()!=null)args.addAll(List.of("--gamma",String.join(",",r.gamma())));
        if(r.unscale())args.add("--unscale-genotype");if(r.robust())args.add("--robust");return List.copyOf(args);
    }
    static Map<Object,Object> replayRequest(Path saved,Path runtime)throws IOException {
        var result=new java.util.LinkedHashMap<Object,Object>(object(json(saved.resolve("request.json"),4_194_304)));
        result.put("runtime_binding",runtime.toString());result.put("gwas_summary",saved.resolve("inputs/summary.ma").toString());
        if(result.get("original_gwas_summary")!=null)result.put("original_gwas_summary",saved.resolve("inputs/original-summary.ma").toString());
        result.put("ld_reference",saved.resolve(text(result.get("ld_format")).equals("sparse")?"inputs/ld/reference.ldm.sparse":"inputs/ld").toString());
        if(result.get("annotation_file")!=null)result.put("annotation_file",saved.resolve("inputs/annotations.tsv").toString());return result;
    }
    static Request saved(Path root)throws IOException {return request(replayRequest(root,root.resolve("runtime-binding.json")));}
}
