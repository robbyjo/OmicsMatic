/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.SeuratDifferentialContracts.*;

/** Closed original limma prepared-matrix RUN/VERIFY/REPLAY. */
public final class LimmaWorkflowCli {
    private LimmaWorkflowCli() { }
    static final String ENGINE="original-limma-prepared-matrix-workflows";
    static final String SCOPE="DEVELOPMENT_SCOPE: original limma3.68.5/edgeR4.10.7/statmod1.5.2 on R4.6.1. Prepared dense LM, voom, explicit edgeR voomLmFit, eBayes/TREAT with source modern/legacy/trend/robust options, batch/covariate removal, matrix normalization and cameraPR. Original namespaces stay unchanged; observational call bindings retain original models. A read-only statmod glmgam.fit on.exit prefix preserves the complete original statistical body with an exact AST inverse and records convergence, including source-suppressed conditions. VERIFY audits saved integrity, literal intake, exported structure and variance/t/P/adjustment/batch arithmetic without R; it does not independently refit original models, parse binary RDS/journal contents or authenticate coordinated replacements. No generic inference fallback, different author edition or whole-paper claim. Capacities are logical/monitored, not OS-enforced quotas.";
    static final String ACTION="Read WARNINGS.md, analysis-status.json, worker/report.json, worker/warnings.txt and logs. SKIP3: dependent analysis skipped; restore the named exact permitted input/runtime/package or retain the skip. FAIL2: no complete result; preserve inputs, original model objects, partials and diagnostics, correct data/design, convergence, integrity, capacity or process failures and retry NEW output. No silent identity, count rounding, version, threshold, population, nonfinite or algorithm repair. "+SCOPE;
    public static void main(String[] args){int code=run(args,System.out,System.err);if(code!=0)System.exit(code);}
    static int run(String[] args,PrintStream out,PrintStream err) {
        if (args.length>0 && args[0].equals("remove-batch")) return LimmaBatch.run(args,out,err);
        if (args.length>0 && args[0].equals("decide")) return LimmaFitCli.decide(Arrays.copyOfRange(args,1,args.length),out,err);
        if (args.length>0 && args[0].equals("fit")) return LimmaFitCli.run(Arrays.copyOfRange(args,1,args.length),out,err);
        if (args.length>0 && args[0].equals("voom")) return LimmaVoom.run(java.util.Arrays.copyOfRange(args,1,args.length),out,err);
        if (args.length>0 && args[0].equals("gene-set")) return LimmaGeneSetCli.run(args,out,err);
        try {
            if(args.length==1&&args[0].equals("--help")){emit(out,LimmaBatch.HELP+LimmaVoom.HELP+LimmaFitCli.HELP+LimmaFitCli.DECIDE_HELP+LimmaGeneSetCli.HELP+"LimmaWorkflowCli --request UTF8_JSON | --verify COMPLETE_BUNDLE\nRUN: original prepared expression/count models, batch removal, normalization or cameraPR. VERIFY: R-free integrity/intake/exported-statistic checks. REPLAY: same declared original workflow into NEW output.\n"+ACTION);return 0;}
            if(args.length==2&&args[0].equals("--verify")){verify(Path.of(args[1]));emit(out,"Verified saved limma capture offline. "+SCOPE);return 0;}
            if(args.length!=2||!args[0].equals("--request"))throw new IOException("Require --request JSON, --verify BUNDLE or --help");
            Path source=Path.of(args[1]).toAbsolutePath().normalize();byte[] original=bytes(source,2_000_000);var raw=parse(original);String mode=text(raw,"mode");
            if(mode.equals("VERIFY")){control(raw,false);verify(resolve(source.getParent(),text(raw,"analysis")));emit(out,"Verified saved limma capture offline. "+SCOPE);return 0;}
            if(mode.equals("REPLAY")) {
                control(raw,true);Path prior=resolve(source.getParent(),text(raw,"analysis"));verify(prior);
                Path destination=resolve(source.getParent(),text(raw,"out"));replayOutput(prior,destination);var request=read(prior.resolve("request.json"));
                for(String key:LimmaWorkflowContracts.INPUTS)if(request.containsKey(key))request.put(key,resolve(prior,text(request,key)).toString());
                var binding=read(prior.resolve("worker/runtime-bindings.json"));
                request.put("rscript",raw.containsKey("rscript")?resolve(source.getParent(),text(raw,"rscript")).toString():text(binding,"rscript"));
                request.put("r_libraries",raw.containsKey("r_libraries")?strings(raw.get("r_libraries"),"r_libraries",1,16):binding.get("libraries"));
                request.put("out",destination.toString());
                return execute(source.getParent(),request,RsemJson.bytes(request),Map.of("analysis",prior.toString(),"seal_sha256",FollowupSupport.hash(prior.resolve("capture-files.json"))),out,err);
            }
            return execute(source.getParent(),raw,original,Map.of(),out,err);
        }catch(LimmaWorkflowRuntime.Unavailable error){emit(err,"SKIP3 — DEPENDENT ANALYSIS SKIPPED: "+error+"\n"+ACTION);return 3;}
        catch(OutOfMemoryError error){emit(err,"FAIL2 — NO COMPLETE RESULT: Java heap exhausted; preserve diagnostics, choose explicit heap/capacities and NEW output. "+ACTION);return 2;}
        catch(Exception error){emit(err,"FAIL2 — NO COMPLETE RESULT: "+error+"\n"+ACTION);return 2;}
    }
    private static void control(Map<String,Object> raw,boolean replay)throws IOException {
        keys(raw,replay?Set.of("schema_version","mode","analysis","out","rscript","r_libraries"):Set.of("schema_version","mode","analysis"));
        if(integer(raw,"schema_version",0,1,1)!=1)throw new IOException("Require schema_version1");text(raw,"analysis");if(replay)text(raw,"out");
    }
    private static int execute(Path parent,Map<String,Object> raw,byte[] original,Map<String,Object> replay,PrintStream out,PrintStream err)throws IOException {
        if(raw.get("profile") instanceof String profile&&!LimmaWorkflowContracts.PROFILES.contains(profile))throw new LimmaWorkflowRuntime.Unavailable("Exact requested limma/edgeR/statmod/R profile is not qualified: "+profile+". Restore the named exact permitted separately qualified profile or retain the skip; adjacent editions are not substituted.");
        var request=LimmaWorkflowContracts.validate(raw);Path root=newOutput(resolve(parent,text(request,"out")));
        var manifest=new LinkedHashMap<String,Object>();manifest.put("schema_version",1);manifest.put("engine",ENGINE);manifest.put("scope",SCOPE);
        manifest.put("profile",request.get("profile"));manifest.put("operation",request.get("operation"));manifest.put("source_request_sha256",LimmaWorkflowRuntime.sha(original));
        int code=2;String error=null;json(root.resolve("analysis-status.json"),state("RUNNING_NO_RESULT_ADMITTED",false,null));
        try {
            Files.write(root.resolve("source-request.json"),original,StandardOpenOption.CREATE_NEW);if(!replay.isEmpty())json(root.resolve("replay-source.json"),replay);
            Files.createDirectory(root.resolve("inputs"));Files.createDirectory(root.resolve("worker"));Files.createDirectory(root.resolve("results"));
            var captured=new LinkedHashMap<String,Object>(raw);captured.put("out",".");var pins=new TreeMap<String,Object>();
            long remaining=((Number)request.get("maximum_input_bytes")).longValue();
            for(String key:LimmaWorkflowContracts.INPUTS)if(raw.containsKey(key)) {
                Path target=root.resolve("inputs/"+key);remaining-=capture(resolve(parent,text(raw,key)),target,remaining);
                pins.put("inputs/"+key,FollowupSupport.hash(target));captured.put(key,"inputs/"+key);
            }
            json(root.resolve("request.json"),captured);var effective=LimmaWorkflowContracts.validate(captured);json(root.resolve("effective-request.json"),effective);
            manifest.put("captured_input_sha256",pins);LimmaWorkflowRuntime.sources(root,false);LimmaWorkflowFiles.prepare(root,effective,false);
            LimmaWorkflowRuntime.run(root,parent,request,manifest);
            for(var entry:pins.entrySet())if(!FollowupSupport.hash(root.resolve(entry.getKey())).equals(entry.getValue()))throw new IOException("Captured input changed during execution");
            LimmaWorkflowRuntime.sources(root,true);LimmaWorkflowFiles.prepare(root,effective,true);LimmaWorkflowAudit.outputs(root,effective,false);code=0;
        }catch(LimmaWorkflowRuntime.Unavailable unavailable){code=3;error=unavailable.toString();}
        catch(Exception failed){error=failed.toString();if(failed instanceof InterruptedException||failed instanceof InterruptedIOException)Thread.currentThread().interrupt();}
        catch(OutOfMemoryError failed){error="Java heap exhausted; choose explicit heap/capacities and NEW output";}
        String status=code==0?"completed-with-warnings":code==3?"SKIP3_DEPENDENT_ANALYSIS_SKIPPED":"FAIL2_NO_COMPLETE_RESULT";
        manifest.put("analysis_status",status);manifest.put("results_admitted",code==0);if(error!=null)manifest.put("error",error);
        json(root.resolve("manifest.json"),manifest);json(root.resolve("analysis-status.json"),state(status,code==0,error));
        Files.writeString(root.resolve("WARNINGS.md"),warningText(root,status,error),StandardCharsets.UTF_8,StandardOpenOption.CREATE_NEW);
        try{seal(root);if(code==0)verify(root);}
        catch(IOException failure){code=2;error=failure.toString();manifest.put("analysis_status","FAIL2_NO_COMPLETE_RESULT");manifest.put("results_admitted",false);manifest.put("verification_error",failure.toString());json(root.resolve("manifest.json"),manifest);json(root.resolve("analysis-status.json"),state("FAIL2_NO_COMPLETE_RESULT",false,failure.toString()));Files.writeString(root.resolve("WARNINGS.md"),warningText(root,"FAIL2_NO_COMPLETE_RESULT",failure.toString()),StandardCharsets.UTF_8);seal(root);}
        emit(code==0?out:err,(code==0?"Completed original limma count analysis: ":code==3?"SKIP3 — DEPENDENT ANALYSIS SKIPPED: ":"FAIL2 — NO COMPLETE RESULT: ")+root);
        if(error!=null)emit(err,"CAUSE / REQUIRED RECOVERY: "+error);
        emit(err,"WARNINGS / REQUIRED ACTIONS: "+root.resolve("WARNINGS.md")+"\n"+ACTION);return code;
    }
    static void verify(Path root)throws IOException {
        root=root.toAbsolutePath().normalize();var recorded=read(root.resolve("capture-files.json"),16_000_000);keys(recorded,Set.of("schema_version","authentication","files"));
        if(integer(recorded,"schema_version",0,1,1)!=1||!Boolean.FALSE.equals(recorded.get("authentication")))throw new IOException("Invalid seal/authentication claim");
        var expected=object(recorded.get("files"),"file pins");var actual=LimmaWorkflowRuntime.footprint(root);actual.remove("capture-files.json");
        if(!actual.keySet().equals(expected.keySet()))throw new IOException("Capture file population differs");
        for(var entry:expected.entrySet())if(!FollowupSupport.hash(safe(root,entry.getKey())).equals(entry.getValue()))throw new IOException("Capture hash differs: "+entry.getKey());
        var manifest=read(root.resolve("manifest.json"));var state=read(root.resolve("analysis-status.json"));
        if(!ENGINE.equals(manifest.get("engine"))||!SCOPE.equals(manifest.get("scope"))||!"completed-with-warnings".equals(manifest.get("analysis_status"))||!Boolean.TRUE.equals(manifest.get("results_admitted"))||!"completed-with-warnings".equals(state.get("status"))||!Boolean.TRUE.equals(state.get("results_admitted"))||!ACTION.equals(state.get("required_action")))throw new IOException("Failed/skipped/incomplete captures are not admitted results");
        var original=read(root.resolve("source-request.json"));LimmaWorkflowContracts.validate(original);
        if(!FollowupSupport.hash(root.resolve("source-request.json")).equals(manifest.get("source_request_sha256")))throw new IOException("Original request identity differs");
        var normalized=new LinkedHashMap<String,Object>(original);normalized.put("out",".");
        for(String key:LimmaWorkflowContracts.INPUTS)if(original.containsKey(key))normalized.put(key,"inputs/"+key);
        if(!same(normalized,read(root.resolve("request.json"))))throw new IOException("Captured request differs from original declared request");
        var effective=LimmaWorkflowContracts.validate(normalized);if(!same(effective,read(root.resolve("effective-request.json"))))throw new IOException("Effective request differs");
        if(!Objects.equals(effective.get("profile"),manifest.get("profile"))||!Objects.equals(effective.get("operation"),manifest.get("operation")))throw new IOException("Model/profile record differs");
        var inputs=object(manifest.get("captured_input_sha256"),"input pins");var wanted=new TreeMap<String,Object>();
        for(String key:LimmaWorkflowContracts.INPUTS)if(effective.containsKey(key)){String name="inputs/"+key;wanted.put(name,FollowupSupport.hash(root.resolve(name)));}
        if(!wanted.equals(inputs))throw new IOException("Captured input inventory differs");
        LimmaWorkflowRuntime.sources(root,true);LimmaWorkflowFiles.prepare(root,effective,true);LimmaWorkflowAudit.outputs(root,effective,true);
        if(!Files.readString(root.resolve("WARNINGS.md"),StandardCharsets.UTF_8).equals(warningText(root,"completed-with-warnings",null)))throw new IOException("Warnings/recovery text differs");
    }
    static void seal(Path root)throws IOException {
        var pins=new TreeMap<String,Object>();for(String name:LimmaWorkflowRuntime.footprint(root).keySet())if(!name.equals("capture-files.json"))pins.put(name,FollowupSupport.hash(safe(root,name)));
        json(root.resolve("capture-files.json"),Map.of("schema_version",1,"authentication",false,"files",pins));
    }
    private static Path safe(Path root,String name)throws IOException {
        Path p=Path.of(name);if(p.isAbsolute()||!p.normalize().equals(p)||name.contains("\\")||name.contains("..")||!root.resolve(p).normalize().startsWith(root))throw new IOException("Unsafe capture member");return root.resolve(p);
    }
    private static long capture(Path source,Path target,long cap)throws IOException {
        if(!Files.exists(source)||!Files.isReadable(source))throw new LimmaWorkflowRuntime.Unavailable("Required permitted input is unavailable: "+source);
        if(!Files.isRegularFile(source,LinkOption.NOFOLLOW_LINKS)||Files.size(source)>cap)throw new IOException("Input is nonregular or exceeds maximum_input_bytes");
        String before=FollowupSupport.hash(source);long count=0;
        try(InputStream input=Files.newInputStream(source);OutputStream output=Files.newOutputStream(target,StandardOpenOption.CREATE_NEW)){
            byte[] buffer=new byte[65536];int read;while((read=input.read(buffer))!=-1){if(Thread.currentThread().isInterrupted())throw new InterruptedIOException("Input capture interrupted");if(read>cap-count)throw new IOException("Input grew beyond declared capacity");output.write(buffer,0,read);count+=read;}}
        if(!before.equals(FollowupSupport.hash(source))||!before.equals(FollowupSupport.hash(target)))throw new IOException("Input changed during capture");return count;
    }
    private static void replayOutput(Path prior,Path destination)throws IOException {
        Path original=prior.toRealPath(),existing=destination.toAbsolutePath().normalize();var missing=new ArrayDeque<Path>();
        while(!Files.exists(existing,LinkOption.NOFOLLOW_LINKS)) {
            if(existing.getParent()==null)throw new IOException("Cannot resolve REPLAY output; choose a NEW directory outside the original analysis");
            missing.addFirst(existing.getFileName());existing=existing.getParent();
        }
        Path actual=existing.toRealPath();for(Path name:missing)actual=actual.resolve(name);
        if(actual.normalize().startsWith(original))throw new IOException("REPLAY output must be outside the original analysis; preserve the parent capture and choose a NEW sibling directory");
    }
    private static Path newOutput(Path root)throws IOException {if(Files.exists(root,LinkOption.NOFOLLOW_LINKS))throw new IOException("Preserve existing output; choose a NEW directory");Files.createDirectories(root.getParent());return Files.createDirectory(root);}
    private static byte[] bytes(Path path,long cap)throws IOException {if(!Files.isRegularFile(path,LinkOption.NOFOLLOW_LINKS)||Files.size(path)>cap)throw new IOException("Require bounded regular JSON input");return Files.readAllBytes(path);}
    private static Map<String,Object> parse(byte[] raw)throws IOException {
        var decoder=StandardCharsets.UTF_8.newDecoder().onMalformedInput(java.nio.charset.CodingErrorAction.REPORT).onUnmappableCharacter(java.nio.charset.CodingErrorAction.REPORT);
        return object(SimpleJson.parse(decoder.decode(java.nio.ByteBuffer.wrap(raw)).toString()),"request");
    }
    private static Map<String,Object> state(String status,boolean admitted,String error){var value=new LinkedHashMap<String,Object>();value.put("schema_version",1);value.put("status",status);value.put("results_admitted",admitted);value.put("required_action",ACTION);if(error!=null)value.put("error",error);return value;}
    private static String warningText(Path root,String status,String error)throws IOException {
        String upstream=Files.isRegularFile(root.resolve("worker/warnings.txt"))?Files.readString(root.resolve("worker/warnings.txt"),StandardCharsets.UTF_8):"No complete upstream warning ledger is available; inspect partials/logs.\n";
        return "# limma warnings and required actions\n\nStatus: "+status+"\n\n"+(error==null?"":error+"\n\n")+ACTION+"\n\n## Original and adapter warnings\n\n"+upstream;
    }
    private static void emit(PrintStream stream,String text){stream.println(text);}
}
