/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.StandardOpenOption;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.TreeMap;
import java.util.concurrent.TimeUnit;
import static org.jlinalg.cli.NextflowFiles.*;

/** Standalone whole-query original RNA workflow; the shared root dispatcher is unchanged. */
public final class AzimuthToolsCli {
    private AzimuthToolsCli() { }
    private static final String STATUS="COMPLETE_SCOPED_ORIGINAL_AZIMUTH051_RNA_AND_NATIVE_EXPORT_AUDIT";
    private static final List<String> ASSETS=List.of("map.R","workflow.py","bind_runtime.py","prepare_runtime.R",
        "resume_runtime.R","prepare_queries.R","marker_snapshot.py","REFERENCES.json","README.md");
    private static final String ACTION="Missing/forbidden exact native Linux Python3.12/R4.6.2/Azimuth0.5.1/Seurat6.0.1 runtime, prepared inputs or explicit public homology-network permission: SKIP3/exit3; skip dependent analysis and finish separate allowed setup. "
        +"Invalid/changed data, source/integrity, process, whole-cohort capacity or numerical failure: FAIL2/exit2; no completed prefix. Read outer WARNINGS.md/FAILURE.json, worker.stderr, session/original.stderr and session/original/ORIGINAL-WARNINGS.txt. "
        +"Require the outer COMPLETED.json and successful --verify. Preserve inputs and the identical producing JAR; fix the named cause using NEW paths and whole-cohort capacities. "
        +"The unchanged original method reads its public homologs.rds URL. allow_reference_network:true is required; matching locked pre/post reads do not authenticate the bytes consumed on the intervening wire read. Analysis never installs software. "
        +"Java scans every exported score/projection and checks original first-maximum labels, scores and assigned/unassigned mass. It does not independently fit anchors, SCT, homology or UMAP, or bind anchors back to reference cells. "
        +"Original class labels and potentially sanitized score-assay feature names are retained separately by position. Missing label weight is not reassigned; zero scores retain original first-class selection and need confidence review. "
        +"Explicit input_profile counts-dgC-original-constructor uses original SeuratObject5.4.0 underscore/pipe-to-dash feature-name behavior. Every supplied/constructed gene ID and complete unchanged count-slot checks remain explicit in CONSTRUCTOR.json. Trusted Seurat RDS bypasses construction. "
        +"Original gene conversion can also change gene populations; all axes/count matrices remain explicit. No custom gene-alias repair or deduplication is performed. Original warnings/nonfinite values are retained; unqualified nonfinite final scores/projections withhold completion. "
        +"No historical author version/reference, QC, label merging, cell exclusions, ADT/ATAC workflow, whole-package functionality or biological reproduction is inferred. Keep local WSL disabled. Saved hashes establish integrity, not execution authentication.";
    private static final String HELP="java -cp omicsmatic.jar org.jlinalg.cli.AzimuthToolsCli --export-preparation NEW\n"
        +"java -cp omicsmatic.jar org.jlinalg.cli.AzimuthToolsCli --request REQUEST.json --python PYTHON312 --out NEW\n"
        +"java -cp omicsmatic.jar org.jlinalg.cli.AzimuthToolsCli --verify SAVED\n"
        +"java -cp omicsmatic.jar org.jlinalg.cli.AzimuthToolsCli --replay-original SAVED --python PYTHON312 --out NEW";
    public static void main(String[] args){System.exit(run(args,System.out,System.err));}
    public static int run(String[] args,PrintStream out,PrintStream err) {
        Path owned=null;boolean created=false;
        try {
            if(Arrays.equals(args,new String[]{"--help"})){out.println(HELP+"\n"+ACTION);return 0;}
            if(args.length==2&&args[0].equals("--verify")) {
                verify(Path.of(args[1]).toAbsolutePath().normalize());out.println("PASS_PORTABLE_NATIVE_AZIMUTH_EXPORTED_TABLES\n"+ACTION);return 0;
            }
            if(args.length==2&&args[0].equals("--export-preparation")) {
                owned=Path.of(args[1]).toAbsolutePath().normalize();directory(owned.getParent());Files.createDirectory(owned);created=true;export(owned);
                Files.writeString(owned.resolve("WARNINGS.md"),"# Preparation export only\n\n"+ACTION,StandardOpenOption.CREATE_NEW);
                writeJson(owned.resolve("PREPARATION-EXPORTED.json"),Map.of("software_install_or_analysis_executed",false,"resources",ASSETS));
                out.println("Exported explicit setup source only: "+owned);return 0;
            }
            var options=new HashMap<String,String>();
            if(args.length%2!=0)throw new IOException(HELP);
            for(int i=0;i<args.length;i+=2)if(options.put(args[i],args[i+1])!=null)throw new IOException("Duplicate option\n"+HELP);
            boolean replay=options.containsKey("--replay-original");
            if(!options.keySet().equals(Set.of(replay?"--replay-original":"--request","--python","--out")))throw new IOException(HELP);
            if(!System.getProperty("os.name").equals("Linux")||!Set.of("amd64","x86_64").contains(System.getProperty("os.arch")))
                throw new NextflowRuntime.Unavailable("Original Azimuth execution requires an existing allowed native Linux x86_64 host; Windows supports saved --verify");
            Path previous=replay?Path.of(options.get("--replay-original")).toAbsolutePath().normalize():null;
            if(replay)verify(previous);
            Path supplied=Path.of(options.get(replay?"--replay-original":"--request")).toAbsolutePath().normalize();
            Path requestFile=replay?supplied.resolve("request.json"):supplied;
            var request=new java.util.LinkedHashMap<Object,Object>(object(json(requestFile,4194304)));
            if(replay) {
                request.put("query_rds",previous.resolve("session/inputs/query.rds").toString());
                request.put("reference_dir",previous.resolve("session/inputs/reference").toString());
                request.put("homolog_table_rds",previous.resolve("session/inputs/homologs.rds").toString());
            }
            Path python=Path.of(options.get("--python")).toRealPath();
            if(!Files.isExecutable(python))throw new NextflowRuntime.Unavailable("Existing allowed Python3.12 interpreter required");
            owned=Path.of(options.get("--out")).toAbsolutePath().normalize();directory(owned.getParent());
            for(String name:List.of("runtime","runtime_binding","query_rds","reference_dir","homolog_table_rds")) {
                Path path=Path.of(text(request.get(name)));
                if(!path.isAbsolute()||!path.normalize().equals(path)||path.startsWith(owned)||owned.startsWith(path))throw new IOException("Canonical explicit input/provider and disjoint NEW output required: "+name);
            }
            for(Path path:List.of(requestFile,producer(),python))if(owned.startsWith(path)||path.startsWith(owned))throw new IOException("Owned output overlaps a protected input/executable");
            capacities(request);Files.createDirectory(owned);created=true;
            Files.writeString(owned.resolve("WARNINGS.md"),"# Azimuth warnings and required actions\n\n"+ACTION+'\n',StandardOpenOption.CREATE_NEW);
            writeJson(owned.resolve("request.json"),request);
            if(replay)writeJson(owned.resolve("REPLAY-OF.json"),Map.of("original",previous.toString(),"completion",pin(previous.resolve("COMPLETED.json"),67108864,()->{}),"original_reexecuted",true));
            Files.copy(producer(),owned.resolve("producer.jar"));Path source=Files.createDirectory(owned.resolve("source"));export(source);
            Path session=owned.resolve("session");
            var command=List.of(python.toString(),"-B",source.resolve("workflow.py").toString(),"--request",owned.resolve("request.json").toString(),"--out",session.toString());
            writeJson(owned.resolve("WORKER.json"),Map.of("argv",command,"python",pin(python,268435456,()->{})));
            var processBuilder=new ProcessBuilder(command).redirectOutput(owned.resolve("worker.stdout").toFile()).redirectError(owned.resolve("worker.stderr").toFile());
            processBuilder.environment().clear();processBuilder.environment().putAll(Map.of("PATH","/usr/bin:/bin","LC_ALL","C","LANG","C","HOME",System.getProperty("user.home"),"PYTHONDONTWRITEBYTECODE","1"));
            Process process=processBuilder.start();long wall=integer(object(request.get("limits")).get("wall_seconds"),1,604800)+1800;
            try {
                if(!process.waitFor(wall,TimeUnit.SECONDS))throw new IOException("Whole worker timed out; no completed prefix admitted");
                if(process.exitValue()==3)throw new NextflowRuntime.Unavailable("Original prerequisite unavailable; read worker.stderr");
                if(process.exitValue()!=0)throw new IOException("Original worker failed with exit "+process.exitValue()+"; read worker.stderr");
            } finally {
                if(process.isAlive()) {process.destroy();if(!process.waitFor(30,TimeUnit.SECONDS))process.destroyForcibly();}
            }
            var worker=object(json(session.resolve("COMPLETED.json"),67108864));
            if(!"COMPLETE_ORIGINAL_AZIMUTH051_PROCESS_AND_CAPTURE_ONLY".equals(worker.get("status")))throw new IOException("Complete original worker required");
            var audit=AzimuthMatrixAudit.audit(session);writeJson(owned.resolve("NATIVE-AUDIT.json"),audit);
            if(replay) {
                if(!same(exports(previous.resolve("session/original"),request),exports(session.resolve("original"),request)))throw new IOException("Complete original numeric/axis/label replay differs; retain both results without completion");
                writeJson(owned.resolve("REPLAY.json"),Map.of("status","PASS_COMPLETE_ORIGINAL_NUMERIC_AXES_LABELS_REPLAY","all_exported_numeric_entries_compared",true,
                    "source_RDS_timestamps_and_serialized_runtime_pointers_compared",false,"original_warnings_retained_separately",true));
            }
            if(!pin(producer(),1000000000,()->{}).equals(pin(owned.resolve("producer.jar"),1000000000,()->{})))throw new IOException("Actual producing JAR changed");
            writeJson(owned.resolve("COMPLETED.json"),Map.of("status",STATUS,"files",files(owned,request),"native_audit",audit,"whole_goal_complete",false));
            verify(owned);out.println("Completed scoped original RNA mapping and native export audit: "+owned);err.println("WARNINGS / REQUIRED ACTIONS: "+owned.resolve("WARNINGS.md"));return 0;
        } catch(Exception|LinkageError|OutOfMemoryError error) {
            int code=error instanceof NextflowRuntime.Unavailable?3:2;
            String status=code==3?"SKIP3_DEPENDENT_AZIMUTH_ANALYSIS_SKIPPED":"FAIL2_NO_COMPLETE_AZIMUTH_RESULT";
            err.println(status+": "+error+"\nREQUIRED ACTION: "+ACTION);
            if(created)try {
                // A failed final check must not leave an outer admission marker.
                Files.deleteIfExists(owned.resolve("COMPLETED.json"));
                writeJson(owned.resolve("FAILURE.json"),Map.of("status",status,"cause",error.toString(),"required_action",ACTION));
                Files.writeString(owned.resolve("WARNINGS.md"),"\n\n# "+status+"\n\n"+error+"\n\n"+ACTION+'\n',StandardOpenOption.CREATE,StandardOpenOption.APPEND);
                err.println("WARNINGS / REQUIRED ACTIONS: "+owned.resolve("WARNINGS.md"));
            }catch(IOException diagnostic){err.println("Unable to save failure diagnostics: "+diagnostic);}
            return code;
        }
    }
    private static void export(Path target)throws IOException {
        for(String name:ASSETS)try(var input=AzimuthToolsCli.class.getResourceAsStream("/org/jlinalg/omics/azimuth051/"+name)) {
            if(input==null)throw new IOException("Missing packaged original workflow source: "+name);Files.copy(input,target.resolve(name));
        }
    }
    private static Path producer()throws Exception {
        Path path=Path.of(AzimuthToolsCli.class.getProtectionDomain().getCodeSource().getLocation().toURI()).toRealPath();
        if(!Files.isRegularFile(path))throw new NextflowRuntime.Unavailable("Use and retain the packaged producing JAR");return path;
    }
    private static long[] capacities(Map<?,?> request)throws IOException {
        var limits=object(request.get("limits"));long workspace=integer(limits.get("workspace_gib"),1,1024),file=integer(limits.get("file_gib"),1,workspace);
        return new long[]{workspace*1073741824L,file*1073741824L};
    }
    private static Map<String,Object> files(Path root,Map<?,?> request)throws IOException {
        long[] caps=capacities(request);var result=new TreeMap<String,Object>();
        for(var entry:tree(root,100000,caps[0],caps[1],()->{}).entrySet()) {
            if(!entry.getValue().kind().equals("file"))throw new IOException("No result links admitted");
            if(!entry.getKey().equals("COMPLETED.json"))result.put(entry.getKey(),entry.getValue().pin());
        }
        return result;
    }
    private static boolean same(Object a,Object b)throws IOException{return NextflowJson.json(a).equals(NextflowJson.json(b));}
    private static Map<String,Object> exports(Path original,Map<?,?> request)throws IOException {
        var result=files(original,request);
        for(String name:List.of("SESSION.txt","ORIGINAL-WARNINGS.txt","original-query.rds"))result.remove(name);
        return result;
    }
    private static void verify(Path root)throws Exception {
        directory(root);var completed=object(json(root.resolve("COMPLETED.json"),67108864));
        var request=object(json(root.resolve("request.json"),4194304));
        if(!STATUS.equals(completed.get("status"))||!same(completed.get("files"),files(root,request)))throw new IOException("No complete unchanged outer mapping result admitted");
        if(!pin(producer(),1000000000,()->{}).equals(pin(root.resolve("producer.jar"),1000000000,()->{})))throw new IOException("Identical actual producing JAR required");
        var actual=AzimuthMatrixAudit.audit(root.resolve("session"));
        if(!same(actual,json(root.resolve("NATIVE-AUDIT.json"),4194304))||!same(actual,completed.get("native_audit")))throw new IOException("Complete native export audit changed");
        for(String name:ASSETS) {
            try(var expected=AzimuthToolsCli.class.getResourceAsStream("/org/jlinalg/omics/azimuth051/"+name)) {
                if(expected==null||!Arrays.equals(expected.readAllBytes(),Files.readAllBytes(root.resolve("source/"+name))))throw new IOException("Captured/producing workflow source differs: "+name);
            }
        }
    }
}
