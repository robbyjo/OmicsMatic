/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;
import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import org.jlinalg.sequence.Mutect2Variants;
import org.jlinalg.sequence.IndexedVariantPopulation;
import static org.jlinalg.cli.NextflowFiles.*;

/** Original Mutect2 calling/filtering, complete capture and portable native checks. */
public final class Mutect2ToolsCli {
    private Mutect2ToolsCli() { }
    static final String KIND="COMPLETE_SCOPED_ORIGINAL_MUTECT2_WORKFLOW";
    static final String ACTION="Read WARNINGS.md, FAILURE.json and every original process stdout/stderr/ledger. Missing, forbidden or unqualified exact prerequisites: SKIP3/exit3; skip dependent analysis, export setup, and supply the permitted original GATK4.7 JAR/Java runtime in a NEW separate binding. Analysis never installs or downloads software. Invalid data, changed input/runtime, nonfinite critical output, numerical/convergence, process or capacity failure: FAIL2/exit2; no complete result. Preserve whole original inputs, every raw/partial/failed output, actual producing JAR and required runtimes; diagnose before NEW output. Never repair names/nonfinite values, subset external inputs to pass, change science/capacity silently or refresh old evidence identities. Original filtering fits run upstream; native checks do not independently refit assembly, likelihoods, contamination or filtering. AF is fitted and is not AD/DP. PoN membership/POPAF are not a paper's population allele frequency. P042's reported tumor VAF<=5% bound is retained; P144's separate in-house caller intersection is not supplied by Mutect2 PASS. GATK4.7 controls do not establish historical4.0/4.1.4.1 parity or whole-paper reproduction. Missing/no-call results and unavailable AF remain explicit and are not negative biological findings. Read-orientation learning and external germline/PoN/contamination inputs are explicit choices. Mitochondrial mode's source-default changes and actual compression/backend messages remain visible. Saved verification requires the identical producing JAR and recomputes selected contracts from all captured bytes; it reruns no fits, readmits no host and does not authenticate execution history.";
    record Step(String name,List<String> argv) {Step {argv=List.copyOf(argv);}}
    record Captured(Map<String,Object> identities,Map<Path,Pin> originals) { }

    public static void main(String[] args){System.exit(run(args,System.out,System.err));}
    static int run(String[] args,PrintStream out,PrintStream err) {
        Path owned=null;
        try {
            if(args.length==0||args.length==1&&args[0].equals("--help")) {
                emit(out,"mutect2-tools --request REQUEST.json --out NEW_DIRECTORY\nmutect2-tools --verify SAVED_BUNDLE --scratch NEW_DIRECTORY\nmutect2-tools --export-setup NEW_DIRECTORY\nComplete explicit single-individual tumor/normal, tumor-only or single-sample mitochondrial calling and original filtering. See docs/mutect2-tools.md.\n"+ACTION);return out.checkError()?2:0;
            }
            if(args.length==2&&args[0].equals("--export-setup")){exportSetup(Path.of(args[1]));emit(out,"Mutect2 setup assets exported; no installation or analysis performed.\n"+ACTION);return out.checkError()?2:0;}
            var options=new LinkedHashMap<String,String>();
            for(int i=0;i<args.length;i+=2)if(i+1>=args.length||!Set.of("--request","--out","--verify","--scratch").contains(args[i])||options.putIfAbsent(args[i],args[i+1])!=null)throw new IOException("Require unique typed Mutect2 value options; see --help");
            if(options.containsKey("--verify")) {
                if(!options.keySet().equals(Set.of("--verify","--scratch")))throw new IOException("Saved verification requires only --verify and --scratch");
                Path scratch=newDirectory(Path.of(options.get("--scratch")));owned=scratch;
                verify(Path.of(options.get("--verify")).toAbsolutePath().normalize(),scratch,()->{});
                emit(out,"Complete saved native Mutect2 contracts verified.\n"+ACTION);return out.checkError()?2:0;
            }
            if(!options.keySet().equals(Set.of("--request","--out")))throw new IOException("New Mutect2 execution requires --request and --out");
            Mutect2Runtime.requireLinux();owned=newDirectory(Path.of(options.get("--out")));
            execute(Path.of(options.get("--request")).toAbsolutePath().normalize(),owned,()->{});
            emit(out,"Complete scoped original Mutect2 workflow and selected native contracts passed: "+owned+"\n"+ACTION);return out.checkError()?2:0;
        }catch(Exception|LinkageError failure) {
            int code=failure instanceof NextflowProcess.Unavailable||failure instanceof NextflowRuntime.Unavailable?3:2;
            if(owned!=null)try {
                if(!Files.exists(owned.resolve("FAILURE.json")))writeJson(owned.resolve("FAILURE.json"),Map.of("status",code==3?"SKIP3":"FAIL2","cause",failure.toString(),"required_action",ACTION,"whole_goal_complete",false));
                if(!Files.exists(owned.resolve("WARNINGS.md")))Files.writeString(owned.resolve("WARNINGS.md"),ACTION+"\n"+failure+"\n",StandardCharsets.UTF_8,StandardOpenOption.CREATE_NEW);
                try(var writer=new PrintWriter(Files.newBufferedWriter(owned.resolve("failure.stacktrace"),StandardCharsets.UTF_8,StandardOpenOption.CREATE_NEW))){failure.printStackTrace(writer);}
            }catch(IOException diagnostic){failure.addSuppressed(diagnostic);}
            emit(err,(code==3?"SKIP3 - ANALYSIS SKIPPED: ":"FAIL2 - NO COMPLETE RESULT: ")+failure+"\n"+ACTION);return code;
        }
    }
    private static void emit(PrintStream stream,String s){stream.writeBytes((s+"\n").getBytes(StandardCharsets.UTF_8));}
    private static Path newDirectory(Path supplied)throws IOException {
        Path p=supplied.toAbsolutePath().normalize();if(p.getParent()==null||!p.getParent().toRealPath().equals(p.getParent()))throw new IOException("New Mutect2 output requires an existing canonical parent");return Files.createDirectory(p);
    }
    static Pin producer(Runnable check)throws IOException {
        try {Path p=Path.of(Mutect2ToolsCli.class.getProtectionDomain().getCodeSource().getLocation().toURI()).toRealPath();
            if(!Files.isRegularFile(p,LinkOption.NOFOLLOW_LINKS)||!p.toString().endsWith(".jar"))throw new NextflowProcess.Unavailable("Use and retain the actual packaged Mutect2 producing JAR");return pin(p,1_000_000_000,check);
        }catch(java.net.URISyntaxException bad){throw new IOException("Mutect2 producing JAR location unavailable",bad);}
    }
    private static void exportSetup(Path supplied)throws IOException {
        Path root=newDirectory(supplied);var files=new TreeMap<String,Object>();
        for(String name:Mutect2Runtime.ASSETS){Files.write(root.resolve(name),Mutect2Runtime.resource(name),StandardOpenOption.CREATE_NEW);files.put(name,Mutect2Runtime.asset(name));}
        String text="MUTECT2 SEPARATE SETUP ONLY\n\nNo installation or analysis was performed. Use Python3.11+ and permitted Linux x86_64 Java17+.\nReuse the existing exact original GATK4.7 JAR if available. Otherwise, from the repository, where installation/downloads are permitted:\npython3 -B tools/literature/install_gatk.py --allow-download --environment /private/NEW_gatk --archive /private/gatk-4.7.0.0.zip --report /private/NEW_install_report --java /usr/bin/java\nThe official complete archive/JAR hashes are in PROFILE.json. Preserve old/corrupt caches and choose new paths. If installation is forbidden or unavailable, skip dependent analysis; ask the administrator to supply the exact permitted offline prerequisite.\n\nFrom this exported setup directory, bind an existing runtime without installation:\npython3 -B bind_runtime.py --gatk /private/exact/gatk.jar --java-home /absolute/actual/JDK_HOME --out /private/NEW_binding_report\nRequire COMPLETED.json; retain all bound files and runtime-binding.json. Existing optional dangling JDK links remain literal. Do not refresh previous bindings.\n\n"+ACTION+"\n";
        Files.writeString(root.resolve("SETUP.txt"),text,StandardCharsets.UTF_8,StandardOpenOption.CREATE_NEW);writeJson(root.resolve("EXPORT.json"),Map.of("status","EXPORTED_MUTECT2_SETUP_ONLY","files",files,"installation_performed",false,"analysis_performed",false));
    }
    static void execute(Path requestFile,Path owned,Runnable check)throws Exception {
        Pin producing=producer(check);Map<?,?> request=Mutect2Request.read(requestFile);Path bundle=Files.createDirectory(owned.resolve("bundle")),work=Files.createDirectory(owned.resolve("workspace"));
        Files.writeString(owned.resolve("WARNINGS.md"),ACTION+"\n",StandardCharsets.UTF_8,StandardOpenOption.CREATE_NEW);
        long maximum=Mutect2Request.capacity(request,"maximum_file_bytes");var originals=new LinkedHashMap<Path,Pin>();var identities=new TreeMap<String,Object>();long[] copied={0};
        copy(requestFile,bundle.resolve("request.json"),bundle,owned,request,originals,identities,copied,check);writeJson(bundle.resolve("effective-request.json"),request);
        Path setup=Files.createDirectory(bundle.resolve("setup"));for(String name:Mutect2Runtime.ASSETS)Files.write(setup.resolve(name),Mutect2Runtime.resource(name),StandardOpenOption.CREATE_NEW);
        var runtime=Mutect2Runtime.open(Path.of(Mutect2Request.unix(request.get("runtime_binding"))),check);Path bound=Files.createDirectory(bundle.resolve("runtime"));
        for(String name:List.of("runtime-binding.json","probe.json","COMPLETED.json","java.stdout","java.stderr","gatk.stdout","gatk.stderr"))
            copy(name.equals("runtime-binding.json")?runtime.file():runtime.file().getParent().resolve(name),bound.resolve(name),bundle,owned,request,originals,identities,copied,check);
        Mutect2Runtime.verifyCaptured(bound,check);
        Path inputs=Files.createDirectory(bundle.resolve("inputs"));var reference=object(request.get("reference"));
        for(var field:Map.of("fasta","reference.fasta","fai","reference.fasta.fai","dictionary","reference.dict").entrySet())
            copy(Path.of(Mutect2Request.unix(reference.get(field.getKey()))),inputs.resolve(field.getValue()),bundle,owned,request,originals,identities,copied,check);
        for(String role:List.of("tumor","normal"))if(request.get(role)!=null) {
            int i=0;for(Object item:list(object(request.get(role)).get("bams"))) {
                var bam=object(item);String name=role+"-"+String.format(Locale.ROOT,"%04d",++i)+".bam";
                copy(Path.of(Mutect2Request.unix(bam.get("bam"))),inputs.resolve(name),bundle,owned,request,originals,identities,copied,check);
                copy(Path.of(Mutect2Request.unix(bam.get("index"))),inputs.resolve(name+".bai"),bundle,owned,request,originals,identities,copied,check);
            }
        }
        for(String role:List.of("germline_resource","panel_of_normals"))if(request.get(role)!=null) {
            var resource=object(request.get(role));String extension=vcfExtension(text(resource.get("vcf"))),index=extension.endsWith(".gz")?".tbi":".idx";
            if(!text(resource.get("index")).endsWith(index))throw new NextflowProcess.Unavailable("Unqualified source VCF index format; supply original complete plain-VCF .idx or BGZF-VCF .tbi after separate permitted setup");
            copy(Path.of(Mutect2Request.unix(resource.get("vcf"))),inputs.resolve(role+extension),bundle,owned,request,originals,identities,copied,check);
            copy(Path.of(Mutect2Request.unix(resource.get("index"))),inputs.resolve(role+extension+index),bundle,owned,request,originals,identities,copied,check);
        }
        for(String field:List.of("intervals","contamination_table","tumor_segmentation"))if(request.get(field)!=null)
            copy(Path.of(Mutect2Request.unix(request.get(field))),inputs.resolve(optionalName(field,text(request.get(field)))),bundle,owned,request,originals,identities,copied,check);
        writeJson(bundle.resolve("input-identities.json"),identities);inventory(bundle,request,check);Map<String,Object> inputAudit=inputAudit(bundle,request,check);writeJson(bundle.resolve("native-input-audit.json"),inputAudit);
        Path source=Files.createDirectory(bundle.resolve("source"));Files.createDirectory(work.resolve("tmp"));Files.createDirectory(work.resolve("home"));
        var environment=environment(owned.toString());
        var steps=commands(request,owned.toString(),runtime.declaration());writeJson(bundle.resolve("source-plan.json"),Map.of("owned",owned.toString(),"cwd",work.toString(),"environment",environment,"steps",stepMetadata(steps)));
        NextflowProcess.Check integrity=()->{check.run();runtime.verify(check);if(!producer(check).equals(producing))throw new IOException("Actual Mutect2 producing JAR changed");for(var row:originals.entrySet())if(!pin(row.getKey(),maximum,check).equals(row.getValue()))throw new IOException("Complete original Mutect2 input/setup file changed: "+row.getKey());};
        for(Step step:steps)NextflowProcess.executeSessionEnvironment(step.argv(),environment,bundle.resolve("process-"+step.name()),work,owned,Mutect2Request.limits(request),integrity,check);
        var findings=findings(bundle,request);writeJson(bundle.resolve("source-findings.json"),findings);requireOutputs(bundle,request);
        var result=variants(bundle,request,check);writeJson(bundle.resolve("native-variant-audit.json"),summary(result));integrity.verify();
        writeJson(bundle.resolve("native-output-index-audit.json"),outputIndexes(bundle,request,check));
        String warning=ACTION+"\n\nSource findings: "+findings+"\nRecords: "+result.records()+"; PASS: "+result.passedRecords()+"; unavailable fitted AF values: "+result.missingGenotypeAlleleFractions()+". These counts are not biological absence or model-accuracy claims.\n";
        if(result.records()==0)warning+="\nNO CALLS: inspect whole-read coverage, the full reference/target intervals and explicit caller/filter settings before any absence claim. The declared model/thresholds produced no emitted records; no population or setting was changed.\n";
        else if(result.passedRecords()==0)warning+="\nALL CALLS FILTERED: inspect every original FILTER/allele-specific filter, source diagnostics and declared model/resources before interpreting the result. No filtered row was removed.\n";
        if(result.missingGenotypeAlleleFractions()>0)warning+="\nUNASSESSABLE AF: inspect the corresponding original genotypes, depths and model diagnostics before AF-based interpretation. Missing fitted AF remains missing; no AD ratio, zero or repaired value is substituted.\n";
        for(var e:object(inputAudit.get("complete_supplied_variant_resources")).entrySet())if(integer(object(e.getValue()).get("records"),0,Long.MAX_VALUE)==0)warning+="\nEMPTY DECLARED RESOURCE "+e.getKey()+": verify the intended complete file, reference and resource coverage; an empty prior resource establishes no population absence.\n";
        Files.writeString(bundle.resolve("WARNINGS.md"),warning,StandardCharsets.UTF_8,StandardOpenOption.CREATE_NEW);
        Files.writeString(owned.resolve("WARNINGS.md"),"\n"+warning,StandardCharsets.UTF_8,StandardOpenOption.APPEND);
        writeJson(bundle.resolve("capture-files.json"),Map.of("kind",KIND,"producer",producing,"files",inventory(bundle,request,check),"hashes_authenticate_execution_history",false));
        Path post=Files.createDirectory(owned.resolve("post-capture-verification"));verify(bundle,post,check);
        writeJson(owned.resolve("COMPLETED.json"),Map.of("status","COMPLETE_SCOPED_ORIGINAL_MUTECT2_CALL_AND_FILTER_WORKFLOW","edition",request.get("edition"),"mode",request.get("mode"),"producer",producing,"whole_goal_complete",false));
    }
    private static void copy(Path source,Path target,Path bundle,Path owned,Map<?,?> request,Map<Path,Pin> originals,Map<String,Object> identities,long[] copied,Runnable check)throws IOException {
        source=source.toAbsolutePath().normalize();HicProIo.disjoint(owned,source);long maximum=Mutect2Request.capacity(request,"maximum_file_bytes");
        if(!Files.exists(source,LinkOption.NOFOLLOW_LINKS))throw new NextflowProcess.Unavailable("Required original Mutect2 input/setup file missing: "+source+"; provide exact permitted whole input or skip");
        Pin before=pin(source,maximum,check);copied[0]=Math.addExact(copied[0],before.bytes());if(copied[0]>Mutect2Request.capacity(request,"maximum_bundle_bytes"))throw new IOException("Entire original Mutect2 captured-input population exceeds byte capacity");
        long bytes=0;try(var in=Files.newInputStream(source,LinkOption.NOFOLLOW_LINKS);var out=Files.newOutputStream(target,StandardOpenOption.CREATE_NEW)) {
            byte[] buffer=new byte[65536];for(int n=in.read(buffer);n!=-1;n=in.read(buffer)){check.run();bytes=Math.addExact(bytes,n);if(bytes>before.bytes()||bytes>maximum)throw new IOException("Complete Mutect2 source file grew/exceeded capacity during capture");out.write(buffer,0,n);}
        }
        if(!pin(source,maximum,check).equals(before)||!pin(target,maximum,check).equals(before))throw new IOException("Whole original Mutect2 captured bytes differ");
        originals.put(source,before);identities.put(bundle.relativize(target).toString().replace('\\','/'),Map.of("original",source.toString(),"identity",before));
    }
    private static String vcfExtension(String name)throws IOException {
        if(name.endsWith(".vcf.gz"))return ".vcf.gz";if(name.endsWith(".vcf"))return ".vcf";throw new NextflowProcess.Unavailable("This exact Mutect2 profile supports complete ordinary .vcf or BGZF .vcf.gz resources; other source formats need separate qualification");
    }
    private static String optionalName(String field,String path)throws IOException {
        if(!field.equals("intervals"))return field+".table";
        if(path.endsWith(".bed"))return "targets.bed";if(path.endsWith(".interval_list"))return "targets.interval_list";
        throw new NextflowProcess.Unavailable("Supply the complete original .bed or .interval_list target file; interval coordinates/formats are never inferred or repaired");
    }
    private static Map<String,String> environment(String root) {
        var e=new TreeMap<String,String>();e.putAll(Map.of("PATH","/usr/bin:/bin","LANG","C.UTF-8","LC_ALL","C.UTF-8","TZ","UTC","HOME",root+"/workspace/home","TMPDIR",root+"/workspace","OMP_NUM_THREADS","1","OPENBLAS_NUM_THREADS","1","MKL_NUM_THREADS","1"));return e;
    }
    private static Map<String,String> inputSources(Map<?,?> request,String originalRequest)throws IOException {
        var result=new TreeMap<String,String>();result.put("request.json",originalRequest);String binding=Mutect2Request.unix(request.get("runtime_binding")),parent=binding.substring(0,binding.lastIndexOf('/')+1);
        for(String name:List.of("runtime-binding.json","probe.json","COMPLETED.json","java.stdout","java.stderr","gatk.stdout","gatk.stderr"))result.put("runtime/"+name,name.equals("runtime-binding.json")?binding:parent+name);
        var reference=object(request.get("reference"));result.put("inputs/reference.fasta",Mutect2Request.unix(reference.get("fasta")));result.put("inputs/reference.fasta.fai",Mutect2Request.unix(reference.get("fai")));result.put("inputs/reference.dict",Mutect2Request.unix(reference.get("dictionary")));
        for(String role:List.of("tumor","normal"))if(request.get(role)!=null) {int i=0;for(Object item:list(object(request.get(role)).get("bams"))) {var bam=object(item);String name="inputs/"+role+"-"+String.format(Locale.ROOT,"%04d",++i)+".bam";result.put(name,Mutect2Request.unix(bam.get("bam")));result.put(name+".bai",Mutect2Request.unix(bam.get("index")));}}
        for(String role:List.of("germline_resource","panel_of_normals"))if(request.get(role)!=null) {var resource=object(request.get(role));String name="inputs/"+role+vcfExtension(text(resource.get("vcf")));result.put(name,Mutect2Request.unix(resource.get("vcf")));result.put(name+(name.endsWith(".gz")?".tbi":".idx"),Mutect2Request.unix(resource.get("index")));}
        for(String field:List.of("intervals","contamination_table","tumor_segmentation"))if(request.get(field)!=null)result.put("inputs/"+optionalName(field,text(request.get(field))),Mutect2Request.unix(request.get(field)));
        return result;
    }
    static List<Step> commands(Map<?,?> request,String root,Map<?,?> runtime)throws IOException {
        String bundle=root+"/bundle",source=bundle+"/source",inputs=bundle+"/inputs",work=root+"/workspace";
        var base=new ArrayList<>(List.of(text(runtime.get("java")),"-Xmx"+integer(request.get("java_heap_mib"),256,262144)+"m","-XX:ActiveProcessorCount=1","-XX:ParallelGCThreads=1","-Djava.io.tmpdir="+work+"/tmp","-Duser.home="+work+"/home","-Dsamjdk.use_async_io_read_samtools=false","-Dsamjdk.use_async_io_write_samtools=false","-Dsamjdk.use_async_io_write_tribble=false","-jar",text(runtime.get("runtime_jar"))));
        var call=new ArrayList<>(base);call.addAll(List.of("Mutect2","-R",inputs+"/reference.fasta"));
        for(String role:List.of("tumor","normal"))if(request.get(role)!=null) {int i=0;for(Object ignored:list(object(request.get(role)).get("bams")))call.addAll(List.of("-I",inputs+"/"+role+"-"+String.format(Locale.ROOT,"%04d",++i)+".bam"));}
        if(request.get("normal")!=null)call.addAll(List.of("--normal-sample",text(object(request.get("normal")).get("sample"))));
        if(request.get("mode").equals("MITOCHONDRIA"))call.addAll(List.of("--mitochondria-mode","true"));
        call.addAll(List.of("--pair-hmm-implementation","LOGLESS_CACHING","--smith-waterman","JAVA","--native-pair-hmm-threads","1","--use-jdk-deflater","true","--use-jdk-inflater","true","--create-output-variant-index","true"));
        if(request.get("intervals")!=null)call.addAll(List.of("-L",inputs+"/"+optionalName("intervals",text(request.get("intervals")))));
        for(String role:List.of("germline_resource","panel_of_normals"))if(request.get(role)!=null)call.addAll(List.of(role.equals("germline_resource")?"--germline-resource":"--panel-of-normals",inputs+"/"+role+vcfExtension(text(object(request.get(role)).get("vcf")))));
        append(call,object(request.get("mutect2_arguments")));
        boolean orientation=Boolean.TRUE.equals(request.get("learn_read_orientation_model"));if(orientation)call.addAll(List.of("--f1r2-tar-gz",source+"/f1r2.tar.gz"));
        call.addAll(List.of("-O",source+"/unfiltered.vcf"));var steps=new ArrayList<Step>();steps.add(new Step("call",call));
        if(orientation){var learn=new ArrayList<>(base);learn.addAll(List.of("LearnReadOrientationModel","-I",source+"/f1r2.tar.gz","-O",source+"/read-orientation-priors.tar.gz"));steps.add(new Step("orientation",learn));}
        var filter=new ArrayList<>(base);filter.addAll(List.of("FilterMutectCalls","-R",inputs+"/reference.fasta","-V",source+"/unfiltered.vcf","--stats",source+"/unfiltered.vcf.stats","--filtering-stats",source+"/filtering-stats.tsv","--use-jdk-deflater","true","--use-jdk-inflater","true","--create-output-variant-index","true"));
        if(request.get("mode").equals("MITOCHONDRIA"))filter.addAll(List.of("--mitochondria-mode","true"));
        if(orientation)filter.addAll(List.of("--orientation-bias-artifact-priors",source+"/read-orientation-priors.tar.gz"));
        if(request.get("contamination_table")!=null)filter.addAll(List.of("--contamination-table",inputs+"/contamination_table.table"));
        if(request.get("tumor_segmentation")!=null)filter.addAll(List.of("--tumor-segmentation",inputs+"/tumor_segmentation.table"));
        append(filter,object(request.get("filter_arguments")));filter.addAll(List.of("-O",source+"/filtered.vcf"));steps.add(new Step("filter",filter));return List.copyOf(steps);
    }
    private static void append(List<String> argv,Map<?,?> values)throws IOException {
        var sorted=new TreeMap<String,Object>();for(var e:values.entrySet())sorted.put(text(e.getKey()),e.getValue());
        for(var e:sorted.entrySet()){argv.add("--"+e.getKey());argv.add(e.getValue()instanceof String s?s:NextflowJson.json(e.getValue()));}
    }
    static List<Map<String,Object>> stepMetadata(List<Step> steps) {
        return steps.stream().map(s->Map.<String,Object>of("name",s.name(),"argv",s.argv())).toList();
    }
    static Map<String,Object> summary(Mutect2Variants.Summary s) {
        var result=new LinkedHashMap<String,Object>();result.put("records",s.records());result.put("alternateAlleles",s.alternateAlleles());
        result.put("passedRecords",s.passedRecords());result.put("filteredRecords",s.filteredRecords());
        result.put("genotypeAlleleFractions",s.genotypeAlleleFractions());result.put("missingGenotypeAlleleFractions",s.missingGenotypeAlleleFractions());
        result.put("finiteNumericValues",s.finiteNumericValues());result.put("depthFractionDifferences",s.depthFractionDifferences());
        result.put("samples",s.samples());result.put("filterCounts",s.filterCounts());return result;
    }
    static Map<String,Object> inputAudit(Path bundle,Map<?,?> request,Runnable check)throws IOException {
        Path inputs=bundle.resolve("inputs");var dictionary=Mutect2Inputs.reference(inputs.resolve("reference.fasta"),inputs.resolve("reference.fasta.fai"),inputs.resolve("reference.dict"));var rows=new ArrayList<Object>();
        long records=0;
        for(String role:List.of("tumor","normal"))if(request.get(role)!=null) {var s=object(request.get(role));int i=0;for(Object ignored:list(s.get("bams"))) {
            var row=Mutect2Inputs.bam(inputs.resolve(role+"-"+String.format(Locale.ROOT,"%04d",++i)+".bam"),text(s.get("sample")),dictionary,Mutect2Request.capacity(request,"maximum_bam_records"),check);rows.add(row);
            records=Math.addExact(records,((Number)row.get("records")).longValue());if(records>Mutect2Request.capacity(request,"maximum_bam_records"))throw new IOException("Complete original Mutect2 cohort exceeds declared total BAM-record capacity");
        }}
        var resources=new TreeMap<String,Object>();
        for(String role:List.of("germline_resource","panel_of_normals"))if(request.get(role)!=null) {
            var r=object(request.get(role));Path vcf=inputs.resolve(role+vcfExtension(text(r.get("vcf"))));
            resources.put(role,IndexedVariantPopulation.inspect(vcf,inputs.resolve("reference.fasta"),dictionary,role.equals("germline_resource"),Mutect2Request.capacity(request,"maximum_variant_records"),check));
        }
        return Map.of("reference_contigs",dictionary.size(),"complete_original_bams",rows,"complete_supplied_variant_resources",resources,"all_original_records_scanned",true,"no_input_subset",true);
    }
    static Map<String,Object> outputIndexes(Path bundle,Map<?,?> request,Runnable check)throws IOException {
        Path inputs=bundle.resolve("inputs");var dictionary=Mutect2Inputs.reference(inputs.resolve("reference.fasta"),inputs.resolve("reference.fasta.fai"),inputs.resolve("reference.dict"));var result=new TreeMap<String,Object>();
        for(String name:List.of("unfiltered.vcf","filtered.vcf"))result.put(name,IndexedVariantPopulation.inspect(bundle.resolve("source/"+name),inputs.resolve("reference.fasta"),dictionary,false,Mutect2Request.capacity(request,"maximum_variant_records"),check));
        return result;
    }
    static Mutect2Variants.Summary variants(Path bundle,Map<?,?> request,Runnable check)throws IOException {
        var samples=new HashSet<String>();samples.add(text(object(request.get("tumor")).get("sample")));if(request.get("normal")!=null)samples.add(text(object(request.get("normal")).get("sample")));
        var cap=new Mutect2Variants.Limits(Mutect2Request.capacity(request,"maximum_variant_records"),(int)Mutect2Request.capacity(request,"maximum_alternate_alleles"),Mutect2Request.capacity(request,"maximum_file_bytes"));
        return Mutect2Variants.inspect(bundle.resolve("inputs/reference.fasta"),bundle.resolve("source/unfiltered.vcf"),bundle.resolve("source/filtered.vcf"),samples,cap,check);
    }
    private static List<String> findings(Path bundle,Map<?,?> request)throws IOException {
        var result=new ArrayList<String>();
        for(String stage:List.of("call","orientation","filter"))for(String stream:List.of("process.stdout","process.stderr")) {
            Path log=bundle.resolve("process-"+stage+"/"+stream);if(!Files.exists(log))continue;
            try(var lines=Files.lines(log,StandardCharsets.UTF_8)){var iterator=lines.iterator();while(iterator.hasNext()) {
                String s=iterator.next();if(s.matches("(?i).*(?:numerical (?:error|failure)|(?:failed to|did not|unable to) converge|convergence (?:failure|failed|not achieved)|\\bNaN\\b|\\bInfinity\\b).*"))throw new IOException("Original Mutect2 numerical/nonfinite diagnostic prevents complete result; inspect "+log);
                if(s.matches("(?i).*\\bWARN(?:ING)?\\b.*")||s.contains("libdeflate")||s.contains("PairHMM")||s.contains("SmithWaterman")||stage.equals("orientation")&&(s.contains("Skipping the reference context")||s.contains("EM converged")))result.add(stage+"/"+stream+": "+s);
                if(result.size()>100_000)throw new IOException("Complete original Mutect2 findings capacity exceeded; no prefix admitted");
            }}
        }
        if(request.get("germline_resource")==null)result.add("No external germline AF resource was declared; no such population model is inferred.");
        if(request.get("panel_of_normals")==null)result.add("No panel of normals was declared; no panel membership or population AF is inferred.");
        if(!Boolean.TRUE.equals(request.get("learn_read_orientation_model")))result.add("Read-orientation artifact learning was explicitly not requested.");return List.copyOf(result);
    }
    private static void requireOutputs(Path bundle,Map<?,?> request)throws IOException {
        var names=new ArrayList<>(List.of("unfiltered.vcf","unfiltered.vcf.idx","unfiltered.vcf.stats","filtered.vcf","filtered.vcf.idx","filtering-stats.tsv"));
        if(Boolean.TRUE.equals(request.get("learn_read_orientation_model")))names.addAll(List.of("f1r2.tar.gz","read-orientation-priors.tar.gz"));
        for(String n:names)if(!Files.isRegularFile(bundle.resolve("source/"+n),LinkOption.NOFOLLOW_LINKS)||Files.size(bundle.resolve("source/"+n))==0)throw new IOException("Complete retained original Mutect2 output missing: "+n);
    }
    static Map<String,Object> inventory(Path bundle,Map<?,?> request,Runnable check)throws IOException {
        var rows=new TreeMap<String,Object>();long total=0;int count=0;
        try(var walk=Files.walk(bundle)){var iterator=walk.iterator();while(iterator.hasNext()) {
            check.run();Path p=iterator.next();if(p.equals(bundle))continue;if(++count>Mutect2Request.capacity(request,"maximum_bundle_members"))throw new IOException("Complete Mutect2 bundle member capacity exceeded");
            String n=member(bundle.relativize(p).toString().replace('\\','/'));if(n.equals("capture-files.json"))continue;
            if(Files.isSymbolicLink(p)||!p.toRealPath().equals(p))throw new IOException("Saved Mutect2 evidence links are forbidden");
            if(Files.isDirectory(p,LinkOption.NOFOLLOW_LINKS))rows.put(n,Map.of("kind","directory"));else {
                Pin identity=pin(p,Mutect2Request.capacity(request,"maximum_file_bytes"),check);total=Math.addExact(total,identity.bytes());if(total>Mutect2Request.capacity(request,"maximum_bundle_bytes"))throw new IOException("Entire Mutect2 evidence exceeds byte capacity");rows.put(n,Map.of("kind","file","identity",identity));
            }
        }}return rows;
    }
    static void verify(Path bundle,Path scratch,Runnable check)throws Exception {
        directory(bundle);HicProIo.disjoint(bundle,scratch);var request=Mutect2Request.read(bundle.resolve("effective-request.json"));
        HicProBundle.same(json(bundle.resolve("request.json"),4_194_304),request,"Original/effective Mutect2 request differs");
        Path sealFile=bundle.resolve("capture-files.json");Pin sealIdentity=pin(sealFile,67_108_864,check);var seal=object(json(sealFile,67_108_864));keys(seal,"kind","producer","files","hashes_authenticate_execution_history");
        if(!KIND.equals(seal.get("kind"))||!Boolean.FALSE.equals(seal.get("hashes_authenticate_execution_history"))||!producer(check).equals(fingerprint(seal.get("producer"),1_000_000_000)))throw new IOException("Require identical actual Mutect2 producing JAR and complete saved capture");
        var before=inventory(bundle,request,check);HicProBundle.same(seal.get("files"),before,"Entire Mutect2 capture differs");
        for(String name:Mutect2Runtime.ASSETS)if(!pin(bundle.resolve("setup/"+name),4_194_304,check).equals(Mutect2Runtime.asset(name)))throw new IOException("Saved Mutect2 setup asset differs "+name);
        var runtime=Mutect2Runtime.verifyCaptured(bundle.resolve("runtime"),check);
        var plan=object(json(bundle.resolve("source-plan.json"),4_194_304));keys(plan,"owned","cwd","environment","steps");String root=Mutect2Request.unix(plan.get("owned"));
        if(!plan.get("cwd").equals(root+"/workspace"))throw new IOException("Saved original Mutect2 cwd differs");var steps=commands(request,root,runtime);HicProBundle.same(plan.get("steps"),stepMetadata(steps),"Saved original Mutect2 commands differ");
        HicProBundle.same(plan.get("environment"),environment(root),"Saved original Mutect2 clean environment differs");
        for(Step step:steps)HicProBundle.checkProcess(bundle.resolve("process-"+step.name()),step.argv(),text(plan.get("cwd")),root,Mutect2Request.limits(request));
        var captured=object(json(bundle.resolve("input-identities.json"),16_777_216));String originalRequest=Mutect2Request.unix(object(captured.get("request.json")).get("original"));var expected=inputSources(request,originalRequest);
        if(!captured.keySet().equals(expected.keySet()))throw new IOException("Saved whole Mutect2 original input/cohort population differs");
        for(var e:captured.entrySet()) {
            var row=object(e.getValue());keys(row,"original","identity");Mutect2Request.unix(row.get("original"));
            if(!row.get("original").equals(expected.get(e.getKey())))throw new IOException("Saved original Mutect2 source path differs from explicit request");
            if(!pin(bundle.resolve(member(text(e.getKey()))),Mutect2Request.capacity(request,"maximum_file_bytes"),check).equals(fingerprint(row.get("identity"),Mutect2Request.capacity(request,"maximum_file_bytes"))))throw new IOException("Complete original Mutect2 input capture changed");
        }
        requireOutputs(bundle,request);HicProBundle.same(json(bundle.resolve("source-findings.json"),16_777_216),findings(bundle,request),"Saved source Mutect2 findings differ");
        var inputs=inputAudit(bundle,request,check);HicProBundle.same(json(bundle.resolve("native-input-audit.json"),16_777_216),inputs,"Complete saved BAM/reference/index native audit differs");
        var result=variants(bundle,request,check);HicProBundle.same(json(bundle.resolve("native-variant-audit.json"),16_777_216),summary(result),"Complete saved Mutect2 variants native audit differs");
        var indices=outputIndexes(bundle,request,check);HicProBundle.same(json(bundle.resolve("native-output-index-audit.json"),16_777_216),indices,"Complete saved original output VCF per-contig index populations differ");writeJson(scratch.resolve("native-output-index-audit.json"),indices);
        writeJson(scratch.resolve("native-input-audit.json"),inputs);writeJson(scratch.resolve("native-variant-audit.json"),summary(result));
        HicProBundle.same(before,inventory(bundle,request,check),"Mutect2 capture changed during native verification");if(!pin(sealFile,67_108_864,check).equals(sealIdentity))throw new IOException("Mutect2 seal changed during verification");
        writeJson(scratch.resolve("VERIFIED.json"),Map.of("status","PASS_COMPLETE_SELECTED_NATIVE_MUTECT2_CONTRACTS","source_reexecuted",false,"host_readmitted",false,"hashes_authenticate_execution_history",false,"whole_goal_complete",false));
    }
}
