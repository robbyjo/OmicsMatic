/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;
import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import org.jlinalg.sequence.IndexedVariantPopulation;
import org.jlinalg.sequence.Strelka2Variants;
import static org.jlinalg.cli.NextflowFiles.*;

/** Original Strelka2 somatic cohort adapter with complete native saved contracts. */
public final class Strelka2ToolsCli {
    private Strelka2ToolsCli() { }
    static final String KIND="COMPLETE_SCOPED_ORIGINAL_STRELKA2_SOMATIC_COHORT";
    static final String ACTION="Read root/bundle WARNINGS.md, FAILURE.json, failure.stacktrace, source-findings.json and every original process/pyflow log. Missing, forbidden or unqualified exact prerequisites: SKIP3/exit3, skip dependent analysis and use exported separate setup or ask the administrator for the exact permitted offline prerequisites. Analysis never installs/downloads software. Invalid data, nonfinite critical output, numerical/convergence, integrity, process or complete-cohort capacity failure: FAIL2/exit2, no complete result. Preserve whole original inputs, every raw/partial/failed output, actual producing JAR/driver classes and required runtimes. Diagnose before NEW paths; never patch upstream, refresh old expected identities, subset external inputs, rename IDs, repair nonfinite values or silently change science/capacity. The original Strelka2.9.10 caller/random-forest models run upstream; native checks do not independently refit them. Original VCF NORMAL/TUMOR names remain literal, with supplied biological sample identities mapped separately. Tier1 count fractions use ref+alt, not DP or a directly reported fitted AF. Missing alignment M5 means reference-build identity remains unassessed; verify the authoritative full reference and alignment provenance before biological interpretation. TARGETED explicitly passes original --exome, which disables high-depth filters. Original unnormalized candidate indels may be ignored; forced SNV sites do not force the supplied ALT. Supply correctly prepared complete original resources and inspect original output; no normalization is performed. P042's tumor VAF<=5% is literal. P132's distinct CPLD-CH/CHIP masks require supplied depth/VAF/binomial/resource/association evidence; no cohort/reference/list mapping is inferred. Polysolver, MuTect1.16, CancerVision, original author inputs and whole papers remain separate. Zero calls, all filtered records and unavailable fractions are not biological absence. Saved verification requires the identical actual producing JAR, reruns no fits, readmits no host and does not authenticate execution history.";
    record Step(String name,List<String> argv){Step{argv=List.copyOf(argv);}}
    public static void main(String[] args){System.exit(run(args,System.out,System.err));}
    static int run(String[] args,PrintStream out,PrintStream err) {
        Path owned=null;
        try {
            if(args.length==0||args.length==1&&args[0].equals("--help")){emit(out,"strelka2-tools --request REQUEST.json --out NEW_DIRECTORY\nstrelka2-tools --verify SAVED_BUNDLE --scratch NEW_DIRECTORY\nstrelka2-tools --export-setup NEW_DIRECTORY\n"+ACTION);return out.checkError()?2:0;}
            if(args.length==2&&args[0].equals("--export-setup")){exportSetup(Path.of(args[1]));emit(out,"Exported separate original Strelka setup; no installation or analysis.\n"+ACTION);return out.checkError()?2:0;}
            var options=new LinkedHashMap<String,String>();for(int i=0;i<args.length;i+=2)if(i+1>=args.length||!Set.of("--request","--out","--verify","--scratch").contains(args[i])||options.putIfAbsent(args[i],args[i+1])!=null)throw new IOException("Require unique typed Strelka option/value pairs");
            if(options.containsKey("--verify")) {
                if(!options.keySet().equals(Set.of("--verify","--scratch")))throw new IOException("Saved verification requires only --verify and --scratch");
                owned=newDirectory(Path.of(options.get("--scratch")));verify(Path.of(options.get("--verify")).toAbsolutePath().normalize(),owned,()->{});
            }else {
                if(!options.keySet().equals(Set.of("--request","--out")))throw new IOException("Original cohort execution requires --request and --out");
                Strelka2Runtime.requireLinux();owned=newDirectory(Path.of(options.get("--out")));execute(Path.of(options.get("--request")).toAbsolutePath().normalize(),owned,()->{});
            }
            emit(out,"Selected complete original Strelka/native contracts passed: "+owned+"\n"+ACTION);return out.checkError()?2:0;
        }catch(Exception|LinkageError failure) {
            int code=failure instanceof NextflowProcess.Unavailable||failure instanceof NextflowRuntime.Unavailable?3:2;
            if(owned!=null)try {
                if(!Files.exists(owned.resolve("FAILURE.json")))writeJson(owned.resolve("FAILURE.json"),Map.of("status",code==3?"SKIP3":"FAIL2","cause",failure.toString(),"required_action",ACTION,"whole_goal_complete",false));
                try(var writer=new PrintWriter(Files.newBufferedWriter(owned.resolve("failure.stacktrace"),StandardCharsets.UTF_8,StandardOpenOption.CREATE_NEW))){failure.printStackTrace(writer);}
                Files.writeString(owned.resolve("WARNINGS.md"),"\n"+(code==3?"ANALYSIS SKIPPED: ":"NO COMPLETE RESULT: ")+failure+"\n"+ACTION+"\n",StandardCharsets.UTF_8,StandardOpenOption.CREATE,StandardOpenOption.APPEND);
            }catch(Exception reporting){failure.addSuppressed(reporting);}
            emit(err,(code==3?"SKIP3 - ANALYSIS SKIPPED: ":"FAIL2 - NO COMPLETE RESULT: ")+failure+"\n"+ACTION);return code;
        }
    }
    private static void emit(PrintStream stream,String value){stream.writeBytes((value+"\n").getBytes(StandardCharsets.UTF_8));}
    private static Path newDirectory(Path supplied)throws IOException {
        Path p=supplied.toAbsolutePath().normalize();if(p.getParent()==null||!p.getParent().toRealPath().equals(p.getParent()))throw new IOException("Require NEW output with existing canonical parent");return Files.createDirectory(p);
    }
    static Pin producer(Runnable check)throws IOException {
        try {Path p=Path.of(Strelka2ToolsCli.class.getProtectionDomain().getCodeSource().getLocation().toURI()).toRealPath();if(!Files.isRegularFile(p)||!p.toString().endsWith(".jar"))throw new NextflowProcess.Unavailable("Use and retain the identical actual packaged Strelka producing JAR");return pin(p,1_000_000_000,check);}
        catch(java.net.URISyntaxException bad){throw new IOException("Actual Strelka producing JAR location unavailable",bad);}
    }
    private static void exportSetup(Path supplied)throws IOException {
        Path root=newDirectory(supplied);var files=new TreeMap<String,Object>();
        for(String name:Strelka2Runtime.ASSETS){Files.write(root.resolve(name),Strelka2Runtime.assetBytes(name),StandardOpenOption.CREATE_NEW);files.put(name,Strelka2Runtime.asset(name));}
        Files.writeString(root.resolve("SETUP.txt"),"STRELKA2 SEPARATE SETUP ONLY\n\nNo installation or analysis was performed. Use permitted Linux x86_64 Python3.11+ for setup.\nReuse a complete permitted Python2.7.15 source prefix: setup copies it completely into a NEW private prefix, initializes its standard cache, and verifies the original source prefix is unchanged. Shared source is never executed.\n\nOffline setup:\npython3 -B prepare_runtime.py --python-source-root /existing/complete/python2715 --runtime-parent /private/NEW_runtime --offline-archive /offline/strelka-2.9.10.centos6_x86_64.tar.bz2 --out /private/NEW_setup\n\nWhere downloads/install are permitted, omit --offline-archive and add --allow-download. Complete original binary/source release hashes and GPL terms are supplied. If prerequisites/install are forbidden or unavailable, skip analysis and request the exact offline prerequisite from the administrator. Never refresh previous bindings. Require setup COMPLETED.json; retain whole runtimes and every setup/failed report. Supply its runtime-binding.json in request-example.json, declare every original BAM/CRAM pair and explicit common reference/resources/capacities, then run the actual project JAR. Read docs/strelka2-tools.md.\n\n"+ACTION+"\n",StandardCharsets.UTF_8,StandardOpenOption.CREATE_NEW);
        writeJson(root.resolve("EXPORT.json"),Map.of("status","EXPORTED_STRELKA2_SETUP_ONLY","files",files,"installation_performed",false,"analysis_performed",false));
    }
    static String pairName(int index){return String.format(Locale.ROOT,"pair-%06d",index+1);}
    private static String alignmentName(String pair,String role,Map<?,?> sample)throws IOException {return "inputs/"+pair+"/"+role+(text(sample.get("format")).equals("CRAM")?".cram":".bam");}
    static Map<String,String> inputSources(Map<?,?> request,String originalRequest)throws IOException {
        var result=new TreeMap<String,String>();result.put("request.json",originalRequest);String binding=Strelka2Request.unix(request.get("runtime_binding")),parent=binding.substring(0,binding.lastIndexOf('/')+1);
        for(String n:List.of("runtime-binding.json","COMPLETED.json","probe.json","isolation.json","python-source-before.json","selected-elf-load-closure.json","python-COMMAND.json","python.stdout","python.stderr","strelka-COMMAND.json","strelka.stdout","strelka.stderr","python-cache-setup-COMMAND.json","python-cache-setup.stdout","python-cache-setup.stderr"))result.put("runtime/"+n,n.equals("runtime-binding.json")?binding:parent+n);
        var reference=object(request.get("reference"));result.put("inputs/reference.fasta",Strelka2Request.unix(reference.get("fasta")));result.put("inputs/reference.fasta.fai",Strelka2Request.unix(reference.get("fai")));
        var pairs=list(request.get("pairs"));for(int i=0;i<pairs.size();i++)for(String role:List.of("normal","tumor")) {
            var sample=object(object(pairs.get(i)).get(role));String name=alignmentName(pairName(i),role,sample);
            result.put(name,Strelka2Request.unix(sample.get("alignment")));result.put(name+(sample.get("format").equals("CRAM")?".crai":".bai"),Strelka2Request.unix(sample.get("index")));
        }
        if(request.get("call_regions")!=null){var row=object(request.get("call_regions"));result.put("inputs/call-regions.bed.gz",Strelka2Request.unix(row.get("bed")));result.put("inputs/call-regions.bed.gz.tbi",Strelka2Request.unix(row.get("index")));}
        for(String role:List.of("indel_candidates","forced_genotypes")){int i=0;for(Object item:list(request.get(role))){var row=object(item);String name="inputs/"+role+"-"+String.format(Locale.ROOT,"%06d",++i)+".vcf.gz";result.put(name,Strelka2Request.unix(row.get("vcf")));result.put(name+".tbi",Strelka2Request.unix(row.get("index")));}}
        return result;
    }
    static Map<String,String> environment(String root,Map<?,?> runtime)throws IOException {
        var env=new TreeMap<String,String>();env.putAll(Map.of("PATH",text(runtime.get("python_root"))+"/bin:/usr/bin:/bin","HOME",root+"/workspace/home","TMPDIR",root+"/workspace","LANG","C.UTF-8","LC_ALL","C.UTF-8","TZ","UTC","OMP_NUM_THREADS","1","OPENBLAS_NUM_THREADS","1","MKL_NUM_THREADS","1","PYTHONDONTWRITEBYTECODE","1"));env.put("PYTHONNOUSERSITE","1");return env;
    }
    static List<Step> commands(Map<?,?> request,String root,Map<?,?> runtime)throws IOException {
        var result=new ArrayList<Step>();var pairs=list(request.get("pairs"));String python=text(runtime.get("python")),strelka=text(runtime.get("strelka_root"));
        for(int i=0;i<pairs.size();i++) {
            String pair=pairName(i),bundle=root+"/bundle",run=bundle+"/source/"+pair+"/workflow";var row=object(pairs.get(i));
            var argv=new ArrayList<>(List.of(python,"-E","-s","-B",strelka+"/bin/configureStrelkaSomaticWorkflow.py","--normalBam",bundle+"/"+alignmentName(pair,"normal",object(row.get("normal"))),"--tumorBam",bundle+"/"+alignmentName(pair,"tumor",object(row.get("tumor"))),"--referenceFasta",bundle+"/inputs/reference.fasta","--callMemMb",Long.toString(Strelka2Request.capacity(request,"call_memory_mib")),"--runDir",run));
            argv.add("--retainTempFiles");
            if(request.get("assay").equals("TARGETED"))argv.add("--exome");if(Boolean.TRUE.equals(request.get("disable_evs")))argv.add("--disableEVS");
            if(request.get("call_regions")!=null)argv.addAll(List.of("--callRegions",bundle+"/inputs/call-regions.bed.gz"));
            for(String role:List.of("indel_candidates","forced_genotypes"))for(int j=0;j<list(request.get(role)).size();j++)argv.addAll(List.of(role.equals("indel_candidates")?"--indelCandidates":"--forcedGT",bundle+"/inputs/"+role+"-"+String.format(Locale.ROOT,"%06d",j+1)+".vcf.gz"));
            result.add(new Step(pair+"-configure",argv));result.add(new Step(pair+"-workflow",List.of(python,"-E","-s","-B",run+"/runWorkflow.py","-m","local","-j",Long.toString(Strelka2Request.capacity(request,"jobs")),"-g",Long.toString(Strelka2Request.capacity(request,"run_memory_gib")))));
        }
        return List.copyOf(result);
    }
    static List<Map<String,Object>> stepMetadata(List<Step> steps){return steps.stream().map(s->Map.<String,Object>of("name",s.name(),"argv",s.argv())).toList();}
    private static void copy(Path source,Path target,Path owned,Map<?,?> request,Map<Path,Pin> originals,Map<String,Object> identities,long[] copied,Runnable check)throws IOException {
        HicProIo.disjoint(owned,source);long maximum=Strelka2Request.capacity(request,"maximum_file_bytes");
        if(!Files.exists(source,LinkOption.NOFOLLOW_LINKS))throw new NextflowProcess.Unavailable("Missing exact original Strelka input/setup file; no analysis: "+source);
        Pin before=pin(source,maximum,check);copied[0]=Math.addExact(copied[0],before.bytes());if(copied[0]>Strelka2Request.capacity(request,"maximum_bundle_bytes"))throw new IOException("Complete declared Strelka input population exceeds bundle capacity");
        Files.createDirectories(target.getParent());try(var in=Files.newInputStream(source);var out=Files.newOutputStream(target,StandardOpenOption.CREATE_NEW)){byte[] buffer=new byte[65536];for(int n;(n=in.read(buffer))>=0;){check.run();if(n>0)out.write(buffer,0,n);}}
        if(!pin(source,maximum,check).equals(before)||!pin(target,maximum,check).equals(before))throw new IOException("Whole original Strelka input changed during complete capture");
        originals.put(source,before);String relative=owned.resolve("bundle").relativize(target).toString().replace('\\','/');identities.put(relative,Map.of("original",source.toString(),"identity",before));
    }
    static Map<String,Object> inputAudit(Path bundle,Map<?,?> request,Runnable check)throws IOException {
        Path inputs=bundle.resolve("inputs"),fasta=inputs.resolve("reference.fasta");var dictionary=Strelka2Inputs.reference(fasta,inputs.resolve("reference.fasta.fai"));var pairs=list(request.get("pairs"));var rows=new ArrayList<Map<String,Object>>();long records=0,maximum=Strelka2Request.capacity(request,"maximum_alignment_records");
        for(int i=0;i<pairs.size();i++) {
            var pair=object(pairs.get(i));var audit=new LinkedHashMap<String,Object>();audit.put("id",pair.get("id"));audit.put("relationship",pair.get("relationship"));
            for(String role:List.of("normal","tumor")) {
                var s=object(pair.get(role));String name=alignmentName(pairName(i),role,s),suffix=s.get("format").equals("CRAM")?".crai":".bai";
                var value=Strelka2Inputs.alignment(bundle.resolve(name),bundle.resolve(name+suffix),text(s.get("format")),text(s.get("sample")),fasta,dictionary,maximum-records,Strelka2Request.capacity(request,"maximum_reference_contig_bases"),check);
                records=Math.addExact(records,integer(value.get("records"),0,Long.MAX_VALUE));audit.put(role,value);
            }rows.add(audit);
        }
        var resources=new TreeMap<String,Object>();for(String role:List.of("indel_candidates","forced_genotypes"))for(int i=0;i<list(request.get(role)).size();i++) {
            String n=role+"-"+String.format(Locale.ROOT,"%06d",i+1)+".vcf.gz";resources.put(n,IndexedVariantPopulation.inspect(inputs.resolve(n),fasta,dictionary,false,Strelka2Request.capacity(request,"maximum_variant_records"),check));
        }
        Object regions=request.get("call_regions")==null?null:Strelka2Regions.inspect(inputs.resolve("call-regions.bed.gz"),inputs.resolve("call-regions.bed.gz.tbi"),dictionary,Strelka2Request.capacity(request,"maximum_interval_records"),check);
        var result=new LinkedHashMap<String,Object>();result.put("complete_declared_pairs",rows);result.put("alignment_record_appearances_across_all_pairs",records);result.put("shared_controls_counted_for_each_declared_pair",true);result.put("complete_supplied_variant_resources",resources);result.put("complete_original_call_regions",regions);result.put("reference_contigs",dictionary.size());result.put("all_source_inputs_preserved",true);return result;
    }
    static Map<String,Object> summary(Strelka2Variants.Summary s) {
        var result=new LinkedHashMap<String,Object>();result.put("kind",s.kind().name());result.put("records",s.records());result.put("passedRecords",s.passedRecords());result.put("filteredRecords",s.filteredRecords());result.put("finiteNumericValues",s.finiteNumericValues());result.put("tierPairs",s.tierPairs());result.put("tier1Fractions",s.tier1Fractions());result.put("zeroTier1Denominators",s.zeroTier1Denominators());result.put("referenceOnlyForcedRecords",s.referenceOnlyForcedRecords());result.put("missingAlternateFractions",s.missingAlternateFractions());result.put("samples",s.samples());result.put("filterCounts",s.filterCounts());result.put("canonicalRecordsSha256",s.canonicalRecordsSha256());return result;
    }
    private static Path variantsDirectory(Path bundle,int i){return bundle.resolve("source/"+pairName(i)+"/workflow/results/variants");}
    static Map<String,Object> variants(Path bundle,Map<?,?> request,Runnable check)throws IOException {
        Path fasta=bundle.resolve("inputs/reference.fasta");var dictionary=Strelka2Inputs.reference(fasta,bundle.resolve("inputs/reference.fasta.fai"));var rows=new TreeMap<String,Object>();long count=0,maximum=Strelka2Request.capacity(request,"maximum_variant_records");
        var forcedSites=new HashSet<Strelka2Variants.ForcedSite>();
        for(int i=0;i<list(request.get("forced_genotypes")).size();i++) {
            Path input=bundle.resolve("inputs/forced_genotypes-"+String.format(Locale.ROOT,"%06d",i+1)+".vcf.gz");
            try(var reader=new htsjdk.variant.vcf.VCFFileReader(input,false);var iterator=reader.iterator()){while(iterator.hasNext()) {
                check.run();var v=iterator.next();forcedSites.add(new Strelka2Variants.ForcedSite(v.getContig(),v.getStart()));
                if(forcedSites.size()>maximum)throw new IOException("Complete distinct declared forced-site lookup exceeds variant capacity; no subset admitted");
            }}
        }
        for(int i=0;i<list(request.get("pairs")).size();i++)for(var kind:Strelka2Variants.Kind.values()) {
            String n=kind==Strelka2Variants.Kind.SNV?"somatic.snvs.vcf.gz":"somatic.indels.vcf.gz";
            var result=Strelka2Variants.inspect(variantsDirectory(bundle,i).resolve(n),fasta,dictionary,kind,!Boolean.TRUE.equals(request.get("disable_evs")),forcedSites,maximum-count,Strelka2Request.capacity(request,"maximum_file_bytes"),check);
            count=Math.addExact(count,result.records());rows.put(pairName(i)+"/"+n,summary(result));
        }
        return Map.of("all_declared_pair_outputs",rows,"records_across_complete_cohort",count,"declared_distinct_forced_sites",forcedSites.size(),"no_original_rows_or_annotations_rewritten",true);
    }
    static Map<String,Object> outputIndexes(Path bundle,Map<?,?> request,Runnable check)throws IOException {
        Path fasta=bundle.resolve("inputs/reference.fasta");var dictionary=Strelka2Inputs.reference(fasta,bundle.resolve("inputs/reference.fasta.fai"));var rows=new TreeMap<String,Object>();
        for(int i=0;i<list(request.get("pairs")).size();i++)for(String n:List.of("somatic.snvs.vcf.gz","somatic.indels.vcf.gz"))rows.put(pairName(i)+"/"+n,IndexedVariantPopulation.inspect(variantsDirectory(bundle,i).resolve(n),fasta,dictionary,false,Strelka2Request.capacity(request,"maximum_variant_records"),check));return rows;
    }
    private static void requireOutputs(Path bundle,Map<?,?> request)throws IOException {
        for(int i=0;i<list(request.get("pairs")).size();i++)for(String n:List.of("runWorkflow.py","results/variants/somatic.snvs.vcf.gz","results/variants/somatic.snvs.vcf.gz.tbi","results/variants/somatic.indels.vcf.gz","results/variants/somatic.indels.vcf.gz.tbi","results/stats/runStats.tsv","results/stats/runStats.xml")) {
            Path p=bundle.resolve("source/"+pairName(i)+"/workflow/"+n);if(!Files.isRegularFile(p,LinkOption.NOFOLLOW_LINKS)||Files.size(p)==0)throw new IOException("Complete retained original Strelka output missing: "+p);
        }
    }
    private static List<String> findings(Path bundle,Map<?,?> request)throws IOException {
        var result=new ArrayList<String>();var logs=new ArrayList<Path>();
        try(var walk=Files.walk(bundle)){walk.filter(Files::isRegularFile).filter(p->{String n=p.getFileName().toString();return n.equals("process.stdout")||n.equals("process.stderr")||p.startsWith(bundle.resolve("source"))&&(n.endsWith("log.txt")||n.startsWith("pyflow_log")&&n.endsWith(".txt")||n.endsWith(".stderr")||n.endsWith("stderr.txt")||n.endsWith(".log"));}).sorted().forEach(logs::add);}
        for(Path log:logs)try(var lines=Files.lines(log,StandardCharsets.UTF_8)){var it=lines.iterator();while(it.hasNext()) {
            String line=it.next();if(line.matches("(?i).*(?:numerical (?:error|failure)|(?:failed to|did not|unable to) converge|convergence (?:failure|failed|not achieved)|(?:likelihood|probability|score|parameter|estimate|rate).*\\b(?:NaN|Infinity)\\b).*"))throw new IOException("Original Strelka numerical/nonfinite diagnostic prevents complete result; inspect "+log);
            if(line.matches("(?i).*\\b(?:WARN(?:ING)?|ignored|skipping)\\b.*"))result.add(bundle.relativize(log).toString().replace('\\','/')+": "+line);
            if(result.size()>100000)throw new IOException("Complete original findings capacity exceeded; no prefix admitted");
        }}
        if(request.get("assay").equals("TARGETED"))result.add("TARGETED explicitly supplies original --exome; original high-depth filters are disabled.");
        if(Boolean.TRUE.equals(request.get("disable_evs")))result.add("Original empirical variant scoring was explicitly disabled; no random-forest result is inferred.");
        if(!list(request.get("indel_candidates")).isEmpty())result.add("Original unnormalized candidate indels may be ignored by Strelka. No input is normalized or independently certified left-normalized here.");
        if(!list(request.get("forced_genotypes")).isEmpty())result.add("Original forced SNV inputs force sites, not the supplied alternate allele. Retain all actual original output alleles.");
        if(list(request.get("indel_candidates")).isEmpty())result.add("No external Manta/other indel candidates were declared; no such candidate workflow is inferred.");return List.copyOf(result);
    }
    private static String warnings(Map<?,?> input,Map<?,?> output,List<String> findings)throws IOException {
        StringBuilder text=new StringBuilder(ACTION+"\n\nOriginal source findings:\n"+findings+"\n");
        for(Object item:list(input.get("complete_declared_pairs"))) {
          var pair=object(item);
          if(object(pair.get("normal")).get("sample").equals(object(pair.get("tumor")).get("sample")))text.append("\nDUPLICATE ORIGINAL SAMPLE LABELS: ").append(pair.get("id")).append(" retains the same supplied label in distinct input files. Verify tumor/control specimen provenance independently; roles are explicit and no label is renamed.\n");
          for(String role:List.of("normal","tumor")) {
            var value=object(pair.get(role));if(!list(value.get("reference_contigs_without_M5_identity_unassessed")).isEmpty())text.append("\nUNASSESSED REFERENCE IDENTITY: ").append(pair.get("id")).append("/").append(role).append(" lacks reference M5 for ").append(value.get("reference_contigs_without_M5_identity_unassessed")).append(". Verify authoritative full reference/alignment provenance before biological interpretation; names/lengths and explicit local decode alone do not certify build identity.\n");
            if(list(value.get("reported_header_sample_labels")).isEmpty()||integer(value.get("records_without_available_SM_evidence"),0,Long.MAX_VALUE)>0)text.append("\nUNASSESSED RECORD SAMPLE IDENTITY: ").append(pair.get("id")).append("/").append(role).append(" has incomplete original RG/SM evidence; records without available SM: ").append(value.get("records_without_available_SM_evidence")).append(". The original caller uses file roles. Verify specimen/file provenance and the explicit supplied label before interpretation; no RG or SM is inserted or repaired.\n");
          }
        }
        for(var entry:object(output.get("all_declared_pair_outputs")).entrySet()) {
            var value=object(entry.getValue());long records=integer(value.get("records"),0,Long.MAX_VALUE),passed=integer(value.get("passedRecords"),0,Long.MAX_VALUE);
            if(records==0)text.append("\nNO CALLS: ").append(entry.getKey()).append(". Inspect whole-read coverage, reference, targets, assay and original settings; zero calls are not biological absence.\n");
            else if(passed==0)text.append("\nALL CALLS FILTERED: ").append(entry.getKey()).append(". Inspect original FILTER/score/read evidence and declared settings before interpretation.\n");
            if(integer(value.get("zeroTier1Denominators"),0,Long.MAX_VALUE)>0)text.append("\nUNAVAILABLE TIER1 FRACTION: ").append(entry.getKey()).append(" has zero ref+alt denominators. Inspect original count tiers; no zero or DP-based fraction is substituted.\n");
            if(integer(value.get("missingAlternateFractions"),0,Long.MAX_VALUE)>0)text.append("\nREFERENCE-ONLY FORCED RECORDS: ").append(entry.getKey()).append(" contains original forced sites without an emitted ALT. All rows are retained and checked against declared forcing inputs; a variant-specific fraction is unavailable. Inspect original source evidence; no alternate allele or AF=0 is invented.\n");
        }
        return text.toString();
    }
    static void execute(Path requestFile,Path owned,Runnable check)throws Exception {
        if(!owned.toString().matches("/[A-Za-z0-9_./-]+"))throw new NextflowProcess.Unavailable("Unqualified original upstream shell output-path encoding; choose a NEW explicit safe output path without renaming biological IDs");
        Pin producing=producer(check);var request=Strelka2Request.read(requestFile);var runtime=Strelka2Runtime.open(Path.of(Strelka2Request.unix(request.get("runtime_binding"))),check);HicProIo.disjoint(owned,runtime.strelka());HicProIo.disjoint(owned,runtime.python().getParent().getParent());
        Path bundle=Files.createDirectory(owned.resolve("bundle")),work=Files.createDirectory(owned.resolve("workspace"));Files.createDirectory(work.resolve("home"));Files.createDirectory(work.resolve("tmp"));Files.createDirectory(bundle.resolve("setup"));
        Files.writeString(owned.resolve("WARNINGS.md"),ACTION+"\n",StandardCharsets.UTF_8,StandardOpenOption.CREATE_NEW);
        for(String name:Strelka2Runtime.ASSETS)Files.write(bundle.resolve("setup/"+name),Strelka2Runtime.assetBytes(name),StandardOpenOption.CREATE_NEW);
        var originals=new LinkedHashMap<Path,Pin>();var identities=new TreeMap<String,Object>();long[] copied={0};
        for(var row:inputSources(request,requestFile.toString()).entrySet())copy(Path.of(row.getValue()),bundle.resolve(row.getKey()),owned,request,originals,identities,copied,check);
        writeJson(bundle.resolve("effective-request.json"),request);writeJson(bundle.resolve("input-identities.json"),identities);inventory(bundle,request,check);var inputs=inputAudit(bundle,request,check);writeJson(bundle.resolve("native-input-audit.json"),inputs);
        Files.writeString(owned.resolve("WARNINGS.md"),"\nPRE-FIT INPUT FINDINGS; no complete model result yet.\n"+warnings(inputs,Map.of("all_declared_pair_outputs",Map.of()),List.of()),StandardCharsets.UTF_8,StandardOpenOption.APPEND);
        Files.createDirectories(bundle.resolve("source"));for(int i=0;i<list(request.get("pairs")).size();i++)Files.createDirectory(bundle.resolve("source/"+pairName(i)));
        var steps=commands(request,owned.toString(),runtime.declaration());var environment=environment(owned.toString(),runtime.declaration());writeJson(bundle.resolve("source-plan.json"),Map.of("owned",owned.toString(),"cwd",work.toString(),"environment",environment,"steps",stepMetadata(steps)));
        if(Files.size(bundle.resolve("source-plan.json"))>16_777_216||Files.size(bundle.resolve("input-identities.json"))>67_108_864||Files.size(bundle.resolve("native-input-audit.json"))>67_108_864)throw new IOException("Complete cohort exceeds native metadata capacity before original fitting; no prefix or subset admitted");inventory(bundle,request,check);
        NextflowProcess.Check integrity=()->{check.run();runtime.verify(check);if(!producer(check).equals(producing))throw new IOException("Actual Strelka producing JAR changed");for(var row:originals.entrySet())if(!pin(row.getKey(),Strelka2Request.capacity(request,"maximum_file_bytes"),check).equals(row.getValue()))throw new IOException("Whole original Strelka input/setup file changed");};
        for(Step step:steps)NextflowProcess.executeSessionEnvironment(step.argv(),environment,bundle.resolve("process-"+step.name()),work,owned,Strelka2Request.limits(request),integrity,check);
        requireOutputs(bundle,request);var finding=findings(bundle,request);writeJson(bundle.resolve("source-findings.json"),finding);var outputs=variants(bundle,request,check);writeJson(bundle.resolve("native-variant-audit.json"),outputs);writeJson(bundle.resolve("native-output-index-audit.json"),outputIndexes(bundle,request,check));integrity.verify();
        String warnings=warnings(inputs,outputs,finding);Files.writeString(bundle.resolve("WARNINGS.md"),warnings,StandardCharsets.UTF_8,StandardOpenOption.CREATE_NEW);Files.writeString(owned.resolve("WARNINGS.md"),"\n"+warnings,StandardCharsets.UTF_8,StandardOpenOption.APPEND);
        writeJson(bundle.resolve("capture-files.json"),Map.of("kind",KIND,"producer",producing,"files",inventory(bundle,request,check),"hashes_authenticate_execution_history",false));verify(bundle,Files.createDirectory(owned.resolve("post-capture-verification")),check);
        writeJson(owned.resolve("COMPLETED.json"),Map.of("status",KIND,"edition","2.9.10","pairs",list(request.get("pairs")).size(),"producer",producing,"whole_goal_complete",false));
    }
    static Map<String,Object> inventory(Path bundle,Map<?,?> request,Runnable check)throws IOException {
        var rows=new TreeMap<String,Object>();long total=0,count=0;
        try(var paths=Files.walk(bundle)){var iterator=paths.iterator();while(iterator.hasNext()) {
            check.run();Path p=iterator.next();if(p.equals(bundle))continue;if(++count>Strelka2Request.capacity(request,"maximum_bundle_members"))throw new IOException("Complete Strelka capture exceeds member capacity");String name=member(bundle.relativize(p).toString().replace('\\','/'));if(name.equals("capture-files.json"))continue;
            if(Files.isSymbolicLink(p)||!p.toRealPath().equals(p))throw new IOException("Saved Strelka evidence links are forbidden");
            if(Files.isDirectory(p,LinkOption.NOFOLLOW_LINKS))rows.put(name,Map.of("kind","directory"));else {Pin identity=pin(p,Strelka2Request.capacity(request,"maximum_file_bytes"),check);total=Math.addExact(total,identity.bytes());if(total>Strelka2Request.capacity(request,"maximum_bundle_bytes"))throw new IOException("Entire Strelka evidence exceeds byte capacity");rows.put(name,Map.of("kind","file","identity",identity));}
        }}return rows;
    }
    static void verify(Path bundle,Path scratch,Runnable check)throws Exception {
        directory(bundle);HicProIo.disjoint(bundle,scratch);var request=Strelka2Request.read(bundle.resolve("effective-request.json"));HicProBundle.same(json(bundle.resolve("request.json"),16_777_216),request,"Original/effective complete Strelka request differs");
        Path sealFile=bundle.resolve("capture-files.json");Pin sealIdentity=pin(sealFile,67_108_864,check);var seal=object(json(sealFile,67_108_864));keys(seal,"kind","producer","files","hashes_authenticate_execution_history");
        if(!KIND.equals(seal.get("kind"))||!Boolean.FALSE.equals(seal.get("hashes_authenticate_execution_history"))||!producer(check).equals(fingerprint(seal.get("producer"),1_000_000_000)))throw new IOException("Require identical actual Strelka producing JAR and complete saved capture");var before=inventory(bundle,request,check);HicProBundle.same(seal.get("files"),before,"Entire Strelka capture differs");
        for(String name:Strelka2Runtime.ASSETS)if(!pin(bundle.resolve("setup/"+name),4_194_304,check).equals(Strelka2Runtime.asset(name)))throw new IOException("Saved original Strelka setup asset differs");
        var runtime=Strelka2Runtime.verifyCaptured(bundle.resolve("runtime"),check);var plan=object(json(bundle.resolve("source-plan.json"),16_777_216));keys(plan,"owned","cwd","environment","steps");String root=Strelka2Request.unix(plan.get("owned"));if(!plan.get("cwd").equals(root+"/workspace"))throw new IOException("Saved original Strelka cwd differs");var steps=commands(request,root,runtime);
        HicProBundle.same(plan.get("steps"),stepMetadata(steps),"Saved original Strelka complete-cohort commands differ");HicProBundle.same(plan.get("environment"),environment(root,runtime),"Saved original Strelka clean environment differs");
        for(Step step:steps)HicProBundle.checkProcess(bundle.resolve("process-"+step.name()),step.argv(),text(plan.get("cwd")),root,Strelka2Request.limits(request));
        var captured=object(json(bundle.resolve("input-identities.json"),67_108_864));String originalRequest=Strelka2Request.unix(object(captured.get("request.json")).get("original"));var expected=inputSources(request,originalRequest);if(!captured.keySet().equals(expected.keySet()))throw new IOException("Saved original whole Strelka input/setup/pair population differs");
        for(var row:captured.entrySet()) {
            var item=object(row.getValue());keys(item,"original","identity");if(!expected.get(row.getKey()).equals(Strelka2Request.unix(item.get("original")))||!pin(bundle.resolve(member(text(row.getKey()))),Strelka2Request.capacity(request,"maximum_file_bytes"),check).equals(fingerprint(item.get("identity"),Strelka2Request.capacity(request,"maximum_file_bytes"))))throw new IOException("Saved original Strelka source mapping or full bytes differ");
        }
        requireOutputs(bundle,request);var sourceFindings=findings(bundle,request);HicProBundle.same(json(bundle.resolve("source-findings.json"),16_777_216),sourceFindings,"Saved original Strelka findings differ");
        var inputs=inputAudit(bundle,request,check);var outputs=variants(bundle,request,check);var indexes=outputIndexes(bundle,request,check);
        HicProBundle.same(json(bundle.resolve("native-input-audit.json"),67_108_864),inputs,"Complete saved alignment/reference/target/resource audit differs");HicProBundle.same(json(bundle.resolve("native-variant-audit.json"),67_108_864),outputs,"Complete saved original Strelka variant audit differs");HicProBundle.same(json(bundle.resolve("native-output-index-audit.json"),67_108_864),indexes,"Complete original output index populations differ");
        if(!utf8(bytes(bundle.resolve("WARNINGS.md"),16_777_216)).equals(warnings(inputs,outputs,sourceFindings)))throw new IOException("Saved scientific findings/warnings differ");
        writeJson(scratch.resolve("native-input-audit.json"),inputs);writeJson(scratch.resolve("native-variant-audit.json"),outputs);writeJson(scratch.resolve("native-output-index-audit.json"),indexes);HicProBundle.same(before,inventory(bundle,request,check),"Strelka capture changed during saved native verification");if(!pin(sealFile,67_108_864,check).equals(sealIdentity))throw new IOException("Saved Strelka seal changed during native verification");
        writeJson(scratch.resolve("VERIFIED.json"),Map.of("status","PASS_COMPLETE_SELECTED_NATIVE_STRELKA2_CONTRACTS","source_reexecuted",false,"host_readmitted",false,"hashes_authenticate_execution_history",false,"whole_goal_complete",false));
    }
}
