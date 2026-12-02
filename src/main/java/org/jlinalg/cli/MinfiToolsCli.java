/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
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
import java.util.UUID;
import java.util.concurrent.TimeUnit;
import org.jlinalg.omics.methylation.MinfiMatrixAudit;
import static org.jlinalg.cli.NextflowFiles.*;

/** Original whole-cohort minfi1.40 execution with native complete-table admission. */
public final class MinfiToolsCli {
    private MinfiToolsCli() { }
    private static final List<String> RESOURCES = List.of("prepare_runtime.py","prepare_runtime.R","preprocess.py","preprocess.R",
        "RUNTIME-BASE.json","REFERENCES.json","REFERENCE-GCS.json","README.md");
    private static final Set<String> PROFILES = Set.of("raw","noob","illumina","quantile","funnorm","noob-quantile");
    private static final Set<String> CAPACITY_OPTIONS=Set.of("--memory-gib","--cpus","--wall-seconds","--workspace-gib","--file-gib");
    private record Capacity(long memoryGib,long cpus,long wallSeconds,long workspaceGib,long fileGib) {
        Capacity {
            if(memoryGib<1||memoryGib>1024||cpus<1||cpus>256||wallSeconds<1||wallSeconds>604000
                ||workspaceGib<1||workspaceGib>896||fileGib<1||fileGib>512||fileGib>workspaceGib)
                throw new IllegalArgumentException("Whole-cohort limits: memory1..1024GiB, CPUs1..256, wall1..604000s, workspace1..896GiB, file1..512GiB and file<=workspace");
        }
        Map<String,Long> document(){return Map.of("memoryGib",memoryGib,"cpus",cpus,"wallSeconds",wallSeconds,"workspaceGib",workspaceGib,"fileGib",fileGib);}
        long workspaceBytes(){return Math.multiplyExact(workspaceGib,1073741824L);}
        long fileBytes(){return Math.multiplyExact(fileGib,1073741824L);}
    }
    private static final String STATUS = "COMPLETE_SCOPED_ORIGINAL_MINFI140_PREPROCESSING_AND_NATIVE_ASSAY_AUDIT";
    private static final String ACTION = "SKIP3/exit3: exact allowed Linux Docker/Python/runtime capability unavailable; skip dependent analysis and complete separate permitted setup. "
        + "FAIL2/exit2: no complete result for invalid/changed input, source/integrity, process, interruption, numerical or capacity failure. "
        + "Read outer WARNINGS.md/FAILURE.json, session/metadata/original-preprocessing.stderr and all ORIGINAL-WARNINGS.txt messages. Require the outer COMPLETED.json and successful MinfiToolsCli --verify. "
        + "An inner R completion marker does not admit the complete adapter result. Correct the named cause using NEW paths; provision whole-cohort resources and increase the named --memory-gib/--cpus/--wall-seconds/--workspace-gib/--file-gib capacity when needed. No analysis command downloads or installs. "
        + "Use original defaults on the entire explicitly supplied cohort; no author-specific probe exclusions, sex/QC recipe, edition or biological result is inferred. "
        + "The Java audit scans all assays, checks MethylSet accessors and source-profile RatioSet assay precedence; it does not independently refit normalization or decode IDAT probe mappings. "
        + "Fresh replay compares all original assay bytes on the same exact provider. Hashes establish saved integrity, not authenticity. Keep local WSL disabled.";
    private static final String HELP = "java -cp omicsmatic.jar org.jlinalg.cli.MinfiToolsCli --export-preparation NEW\n"
        + "java -cp omicsmatic.jar org.jlinalg.cli.MinfiToolsCli --runtime EXACT_RUNTIME --samples SAMPLES.tsv --idat-root IDATS --profile raw|noob|illumina|quantile|funnorm|noob-quantile --python PYTHON312 --out NEW\n"
        + "Optional whole-cohort capacities: --memory-gib 6 --cpus 2 --wall-seconds 3600 --workspace-gib 32 --file-gib 2\n"
        + "java -cp omicsmatic.jar org.jlinalg.cli.MinfiToolsCli --verify SAVED\n"
        + "java -cp omicsmatic.jar org.jlinalg.cli.MinfiToolsCli --replay-original SAVED --runtime EXACT_RUNTIME --python PYTHON312 --out NEW";

    public static void main(String[] args) { System.exit(run(args,System.out,System.err)); }
    public static int run(String[] args, PrintStream out, PrintStream err) {
        Path root=null; boolean created=false;
        try {
            if (Arrays.equals(args,new String[]{"--help"})) {out.println(HELP+"\n"+ACTION);return 0;}
            if (args.length==2 && args[0].equals("--verify")) {verify(Path.of(args[1]).toAbsolutePath().normalize());out.println("PASS_PORTABLE_MINFI140_CAPTURE_AND_NATIVE_ASSAYS\n"+ACTION);return 0;}
            if (args.length==2 && args[0].equals("--export-preparation")) {
                root=Path.of(args[1]).toAbsolutePath().normalize();directory(root.getParent());createPrivate(root);created=true;export(root);
                writeJson(root.resolve("PREPARATION-EXPORTED.json"),Map.of("resources",RESOURCES,"downloads_or_installs_executed",false,"analysis_executed",false));
                out.println("Exact preparation/analysis source exported. Installation is a separate explicit command; read README.md.\n"+ACTION);return 0;
            }
            var options=new HashMap<String,String>();
            if (args.length%2!=0) throw new IOException(HELP);
            for(int i=0;i<args.length;i+=2) if(!args[i].startsWith("--")||options.put(args[i],args[i+1])!=null) throw new IOException("Duplicate/invalid option\n"+HELP);
            boolean replay=options.containsKey("--replay-original");
            Set<String> expected=replay?Set.of("--replay-original","--runtime","--python","--out"):
                Set.of("--runtime","--samples","--idat-root","--profile","--python","--out");
            var allowed=new java.util.HashSet<>(expected);allowed.addAll(CAPACITY_OPTIONS);
            if(!options.keySet().containsAll(expected)||!allowed.containsAll(options.keySet())) throw new IOException(HELP);
            if(!System.getProperty("os.name").equals("Linux")||!Set.of("amd64","x86_64").contains(System.getProperty("os.arch")))
                throw new NextflowRuntime.Unavailable("Original minfi1.40 execution requires allowed x86_64 Linux; portable --verify is available on Windows");
            Path previous=null;
            if(replay) {previous=Path.of(options.get("--replay-original")).toAbsolutePath().normalize();verify(previous);}
            Capacity baseline=replay?capturedCapacity(previous):new Capacity(6,2,3600,32,2);
            Capacity capacity=new Capacity(option(options,"--memory-gib",baseline.memoryGib()),option(options,"--cpus",baseline.cpus()),option(options,"--wall-seconds",baseline.wallSeconds()),option(options,"--workspace-gib",baseline.workspaceGib()),option(options,"--file-gib",baseline.fileGib()));
            Path python=Path.of(options.get("--python")).toAbsolutePath().normalize();
            if(!Files.isExecutable(python)) throw new NextflowRuntime.Unavailable("Supply an existing permitted Python3.12 executable");
            Path realPython=python.toRealPath();Pin interpreter=pin(realPython,268435456L,()->{});
            var environment=new HashMap<String,String>(Map.of("PATH","/usr/bin:/bin","LANG","C.UTF-8","LC_ALL","C.UTF-8","TZ","UTC","PYTHONDONTWRITEBYTECODE","1"));
            Path privatePythonLib=realPython.getParent().getParent().resolve("lib");
            if(Files.isRegularFile(privatePythonLib.resolve("libpython3.12.so.1.0")))environment.put("LD_LIBRARY_PATH",privatePythonLib.toRealPath().toString());
            String profile=replay?text(object(json(previous.resolve("COMPLETED.json"),67108864)).get("profile")):options.get("--profile");
            if(!PROFILES.contains(profile)) throw new NextflowRuntime.Unavailable("Unsupported original minfi default profile");
            Path runtime=Path.of(options.get("--runtime")).toAbsolutePath().normalize();
            Path samples=replay?previous.resolve("session/samples.tsv"):Path.of(options.get("--samples")).toAbsolutePath().normalize();
            Path inputs=replay?previous.resolve("session/inputs"):Path.of(options.get("--idat-root")).toAbsolutePath().normalize();
            root=Path.of(options.get("--out")).toAbsolutePath().normalize();directory(root.getParent());
            for(Path external:List.of(runtime,samples,inputs,python)) if(root.startsWith(external)||external.startsWith(root)) throw new IOException("Owned output must be disjoint from original inputs/runtime/executable");
            Path producer=producer();Pin implementation=pin(producer,1000000000L,()->{});createPrivate(root);created=true;
            Files.writeString(root.resolve("WARNINGS.md"),"# INCOMPLETE: no minfi result admitted\n\n"+ACTION+"\n",StandardCharsets.UTF_8,StandardOpenOption.CREATE_NEW);
            Path bridge=Files.createDirectory(root.resolve("bridge"));export(bridge);Files.copy(producer,root.resolve("producer.jar"));
            String owner=UUID.randomUUID().toString().replace("-","");writeJson(root.resolve("request.json"),Map.of("profile",profile,"runtime",runtime.toString(),"samples",samples.toString(),"idat_root",inputs.toString(),"python",python.toString(),"python_binary",interpreter,"resolved_python",realPython.toString(),"ld_library_path",environment.getOrDefault("LD_LIBRARY_PATH",""),"owner",owner,"capacity",capacity.document()));
            var command=new ArrayList<String>(List.of(python.toString(),"-B",bridge.resolve("preprocess.py").toString(),"--runtime",runtime.toString(),"--samples",samples.toString(),"--idat-root",inputs.toString(),"--profile",profile,"--out",root.resolve("session").toString(),"--owner-token",owner,"--memory-gib",Long.toString(capacity.memoryGib()),"--cpus",Long.toString(capacity.cpus()),"--wall-seconds",Long.toString(capacity.wallSeconds())));
            Path ownedRoot=root;
            long bridgeSeconds=capacity.wallSeconds()+600;
            var limits=new NextflowProcess.Limits(Math.multiplyExact(bridgeSeconds,1000L),8589934592L,bridgeSeconds,capacity.fileBytes(),1024,capacity.workspaceBytes(),100000,32,128,1073741824L,500);
            try {
                NextflowProcess.executeSession(command,environment,
                    root.resolve("process"),root,root,limits,()->{},()->{if(Thread.currentThread().isInterrupted())throw new java.util.concurrent.CancellationException("Owned minfi analysis interrupted");});
            } catch(NextflowProcess.UnexpectedExit failure) {
                if(failure.exitCode==3)throw new NextflowRuntime.Unavailable("Original bridge reported a missing/forbidden prerequisite; read process/process.stderr and session/FAILURE.json");throw failure;
            } finally {stopOwned(ownedRoot,owner);}
            if(!interpreter.equals(pin(realPython,268435456L,()->{})))throw new IOException("Selected controller interpreter changed during execution");
            var original=object(json(root.resolve("session/ORIGINAL-COMPLETED.json"),67108864));
            if(!"COMPLETE_ORIGINAL_MINFI140_PREPROCESSING".equals(original.get("status"))||!profile.equals(original.get("profile"))
                ||integer(original.get("input_samples"),1,100000)!=integer(original.get("output_samples"),1,100000)) throw new IOException("Original complete cohort/profile differs");
            writeJson(root.resolve("NATIVE-AUDIT.json"),SimpleJson.parse(MinfiMatrixAudit.audit(root.resolve("session"))));
            validateSourceCounts(root);
            if(previous!=null) {
                if(!same(assayPins(root.resolve("session")),assayPins(previous.resolve("session")))) throw new IOException("Fresh complete original replay differs in assay bytes/axes/markers");
                writeJson(root.resolve("ORIGINAL-REPLAY.json"),Map.of("status","PASS_COMPLETE_ORIGINAL_ASSAY_BYTE_REPLAY","previous_completion",pin(previous.resolve("COMPLETED.json"),67108864,()->{}),"independent_normalization_refit",false));
            }
            if(!implementation.equals(pin(producer,1000000000L,()->{}))||!implementation.equals(pin(root.resolve("producer.jar"),1000000000L,()->{}))) throw new IOException("Producing JAR changed");
            var numeric=object(json(root.resolve("NATIVE-AUDIT.json"),67108864));
            long missing=integer(numeric.get("NA"),0,1000000000000L),nan=integer(numeric.get("NaN"),0,1000000000000L),infinite=integer(numeric.get("infinities"),0,1000000000000L);
            String markers="Exported assay-cell markers: NA="+missing+", NaN="+nan+", infinities="+infinite+". Read NATIVE-AUDIT.json for each complete assay; counts include distinct exported representations of the same probe.\n\n";
            if(missing+nan+infinite>0)markers="**Source missing/nonfinite values are present. Review the named assays and an explicit downstream QC recipe before inference; no value was repaired.**\n\n"+markers;
            if(Files.exists(root.resolve("session/ORIGINAL-WARNINGS.txt")))markers+="**Original R warnings are present. Read session/ORIGINAL-WARNINGS.txt and the complete original stderr before downstream use.**\n\n";
            Files.writeString(root.resolve("WARNINGS.md"),"# Original minfi1.40: warnings and required actions\n\n"+markers+ACTION+"\n",StandardCharsets.UTF_8,StandardOpenOption.TRUNCATE_EXISTING);
            writeJson(root.resolve("COMPLETED.json"),Map.of("status",STATUS,"profile",profile,"files",filePins(root),"whole_paper_reproduced",false,"independent_normalization_refit",false));
            verify(root);out.println("COMPLETE_SCOPED_ORIGINAL_MINFI140_AND_NATIVE_ASSAYS "+root+"\n"+ACTION);return 0;
        } catch(Exception|LinkageError|OutOfMemoryError failure) {
            int code=failure instanceof NextflowRuntime.Unavailable?3:2;
            if(created&&root!=null)try {
                Files.deleteIfExists(root.resolve("COMPLETED.json"));writeJson(root.resolve("FAILURE.json"),Map.of("status",code==3?"SKIP3":"FAIL2","error",failure.toString(),"required_action",ACTION));
                Files.writeString(root.resolve("WARNINGS.md"),"# "+(code==3?"SKIP3: dependent analysis skipped":"FAIL2: NO COMPLETE RESULT")+"\n\n"+failure+"\n\n"+ACTION+"\n",StandardCharsets.UTF_8,StandardOpenOption.CREATE,StandardOpenOption.TRUNCATE_EXISTING);
            } catch(IOException diagnostic) {failure.addSuppressed(diagnostic);}
            err.println((code==3?"SKIP3: ":"FAIL2: ")+failure+"\n"+ACTION);return code;
        }
    }
    private static long option(Map<String,String> values,String name,long fallback) throws IOException {
        String literal=values.get(name);if(literal==null)return fallback;
        if(!literal.matches("[1-9][0-9]{0,8}"))throw new IOException("Require an explicit positive whole-number capacity: "+name);
        return Long.parseLong(literal);
    }
    private static Capacity capturedCapacity(Path root) throws IOException {
        var source=object(object(json(root.resolve("request.json"),67108864)).get("capacity"));
        return new Capacity(integer(source.get("memoryGib"),1,1024),integer(source.get("cpus"),1,256),integer(source.get("wallSeconds"),1,604000),integer(source.get("workspaceGib"),1,896),integer(source.get("fileGib"),1,512));
    }
    private static void createPrivate(Path root) throws IOException {
        if(root.getFileSystem().supportedFileAttributeViews().contains("posix"))
            Files.createDirectory(root,java.nio.file.attribute.PosixFilePermissions.asFileAttribute(java.nio.file.attribute.PosixFilePermissions.fromString("rwx------")));
        else Files.createDirectory(root);
    }
    private static Path producer() throws Exception {
        Path path=Path.of(MinfiToolsCli.class.getProtectionDomain().getCodeSource().getLocation().toURI()).toAbsolutePath().normalize();
        if(!Files.isRegularFile(path)||!path.getFileName().toString().endsWith(".jar"))throw new NextflowRuntime.Unavailable("Use the exact packaged producing JAR");return path;
    }
    private static void export(Path root) throws IOException {
        for(String name:RESOURCES)try(var input=MinfiToolsCli.class.getResourceAsStream("/org/jlinalg/omics/minfi140/"+name)) {
            if(input==null)throw new IOException("Missing packaged minfi source: "+name);Files.copy(input,root.resolve(name));
        }
    }
    private static boolean same(Object a,Object b) throws IOException {return NextflowJson.json(a).equals(NextflowJson.json(b));}
    private static Map<String,Object> filePins(Path root) throws IOException {
        Capacity capacity=capturedCapacity(root);
        var entries=tree(root,100000,capacity.workspaceBytes(),capacity.fileBytes(),()->{});var result=new TreeMap<String,Object>();
        for(var entry:entries.entrySet()) {
            if(!entry.getValue().kind().equals("file"))throw new IOException("No links in a minfi result capture");
            if(!entry.getKey().equals("COMPLETED.json"))result.put(entry.getKey(),entry.getValue().pin());
        }
        return result;
    }
    private static Map<String,Object> assayPins(Path session) throws IOException {
        Capacity capacity=capturedCapacity(session.getParent());var result=new TreeMap<String,Object>();
        for(var entry:tree(session.resolve("assays"),100000,capacity.workspaceBytes(),capacity.fileBytes(),()->{}).entrySet()) {
            if(!entry.getValue().kind().equals("file"))throw new IOException("No links in original assay tables");result.put(entry.getKey(),entry.getValue().pin());
        }
        return result;
    }
    private static void verify(Path root) throws Exception {
        directory(root);var completed=object(json(root.resolve("COMPLETED.json"),67108864));
        if(!STATUS.equals(completed.get("status"))||!PROFILES.contains(text(completed.get("profile"))))throw new IOException("No complete original minfi adapter result admitted");
        if(!same(completed.get("files"),filePins(root)))throw new IOException("Complete minfi capture changed");
        if(!pin(producer(),1000000000L,()->{}).equals(pin(root.resolve("producer.jar"),1000000000L,()->{})))throw new IOException("Exact producing JAR required for portable verification");
        if(!same(json(root.resolve("NATIVE-AUDIT.json"),67108864),SimpleJson.parse(MinfiMatrixAudit.audit(root.resolve("session")))))throw new IOException("Complete native assay audit changed");
        validateSourceCounts(root);
    }
    private static void validateSourceCounts(Path root) throws IOException {
        var original=object(json(root.resolve("session/ORIGINAL-COMPLETED.json"),67108864));
        var audit=object(json(root.resolve("NATIVE-AUDIT.json"),67108864));
        var request=object(json(root.resolve("request.json"),67108864));
        String profile=Files.readString(root.resolve("session/PROFILE.txt"),StandardCharsets.US_ASCII).trim();
        if(!profile.equals(request.get("profile"))||!profile.equals(original.get("profile"))
            ||!"COMPLETE_ORIGINAL_MINFI140_PREPROCESSING".equals(original.get("status")))throw new IOException("Original/captured profile or completion differs");
        boolean methyl=Set.of("raw","noob","illumina").contains(profile);
        Set<String> stored=methyl?Set.of("Meth","Unmeth"):profile.equals("funnorm")?Set.of("Beta","CN"):Set.of("M","CN");
        if(!Boolean.valueOf(methyl).equals(original.get("methyl_set"))||!new java.util.HashSet<>(strings(original.get("stored_assays"))).equals(stored))
            throw new IOException("Original profile stored-assay precedence differs");
        for(String field:List.of("input_addresses","raw_probes","output_probes","output_samples"))
            if(integer(original.get(field),1,1000000000L)!=integer(audit.get(field),1,1000000000L))throw new IOException("Original complete population count differs: "+field);
        if(integer(original.get("input_samples"),1,100000)!=integer(audit.get("output_samples"),1,100000))throw new IOException("Complete sample population differs");
        for(var entry:object(audit.get("per_assay")).entrySet()) {
            String name=text(entry.getKey());var actual=object(entry.getValue());
            var declared=object(json(root.resolve("session/assays/"+name+"/MATRIX.json"),1048576));
            for(String field:List.of("rows","columns","NA_count","NaN_count","positive_infinity_count","negative_infinity_count"))
                if(integer(actual.get(field),0,1000000000000L)!=integer(declared.get(field),0,1000000000000L))throw new IOException("R/native matrix dimensions or numeric marker counts differ: "+name+" "+field);
        }
    }
    /** Docker daemon children are outside the Python/CLI process tree: stop only our exact ID and label. */
    private static void stopOwned(Path root,String nonce) throws Exception {
        boolean interrupted=Thread.interrupted();
        try {
            Path cid=root.resolve("session/container.cid");if(!Files.exists(cid))return;
            String id=utf8(bytes(cid,256)).trim();if(!id.matches("[a-f0-9]{64}"))throw new IOException("Invalid owned container ID; preserve indeterminate attempt");
            Path docker=Path.of("/usr/bin/docker");if(!Files.isExecutable(docker))throw new IOException("Owned container cleanup requires the admitted /usr/bin/docker executable");
            Path owner=root.resolve("session/metadata/CONTAINER-OWNER.json");var declared=object(json(owner,8192));
            if(!nonce.equals(declared.get("nonce"))||!docker.toString().equals(declared.get("docker")))throw new IOException("Owned cleanup identity differs; never stop another container");
            int status=docker(root,"cleanup-inspect",List.of(docker.toString(),"inspect",id));
            if(status!=0) {String error=Files.readString(root.resolve("cleanup-inspect.stderr"));if(error.contains("No such object")||error.contains("No such container"))return;throw new IOException("Owned container observation failed; state indeterminate");}
            var observed=object(list(json(root.resolve("cleanup-inspect.stdout"),1048576)).get(0));
            var labels=object(object(observed.get("Config")).get("Labels"));if(!nonce.equals(labels.get("org.omicsmatic.minfi140.analysis")))throw new IOException("Owner label differs; never stop this container");
            if(Boolean.TRUE.equals(object(observed.get("State")).get("Running"))) {
                if(docker(root,"cleanup-stop",List.of(docker.toString(),"stop","--time","15",id))!=0)throw new IOException("Owned labeled container stop failed; no complete result");
            }
        } finally {if(interrupted)Thread.currentThread().interrupt();}
    }
    private static int docker(Path root,String label,List<String> command) throws Exception {
        var builder=new ProcessBuilder(command).redirectOutput(root.resolve(label+".stdout").toFile()).redirectError(root.resolve(label+".stderr").toFile());
        builder.environment().clear();builder.environment().putAll(Map.of("PATH","/usr/bin:/bin","HOME",root.toString(),"LANG","C.UTF-8"));
        Process process=builder.start();if(!process.waitFor(45,TimeUnit.SECONDS)){process.destroyForcibly();process.waitFor(10,TimeUnit.SECONDS);throw new IOException("Owned container observation/stop timed out; preserve indeterminate attempt");}return process.exitValue();
    }
}
