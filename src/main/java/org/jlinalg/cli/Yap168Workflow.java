/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.*;
import htsjdk.samtools.reference.FastaSequenceIndex;
import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.regex.Pattern;
import org.jlinalg.sequence.FastaIndexes;
import org.jlinalg.sequence.Yap168ReadSplitter;
import static org.jlinalg.cli.NextflowFiles.*;

/** Complete declared cell cohorts through original deposited one/two-pass stages. */
final class Yap168Workflow {
    private Yap168Workflow() { }
    record Captured(Path original,Identity identity,Path copy) { }
    record Mapped(Path bam,BismarkBams.Inspection inspected,Path unmapped) { }
    record End(Mapped sorted,Mapped deduplicated,Map<String,Object> result) { }
    static void execute(Path originalRequest,Path root,Runnable cancellation)throws IOException {
        BismarkRuntime.requireLinux();BismarkRuntime.safe(root.toString());
        Identity requestIdentity=identity(originalRequest,5000000,cancellation);Path copiedRequest=root.resolve("request.json");Files.copy(originalRequest,copiedRequest);
        if(!requestIdentity.equals(identity(originalRequest,5000000,cancellation))||!requestIdentity.pin().equals(pin(copiedRequest,5000000,cancellation)))throw new IOException("Whole YAP request changed during capture");
        var request=Yap168Request.parse(object(json(copiedRequest,5000000)));long started=System.nanoTime();
        Runnable clock=()->{cancellation.run();if((System.nanoTime()-started)/1000000>=request.limits().wall())throw new java.util.concurrent.CancellationException("Whole YAP cohort wall capacity exceeded; no completed prefix");};
        var mapper=BismarkRuntime.open(request.bismarkBinding(),request.bismark(),request.aligner(),clock);var runtime=Yap168Runtime.open(request.yapBinding(),clock);
        var engine=new Engine(root,request,mapper,runtime,clock,started);engine.captured.add(new Captured(originalRequest,requestIdentity,copiedRequest));engine.copiedBytes=requestIdentity.pin().bytes();
        Path producer;try{producer=Path.of(Yap168Workflow.class.getProtectionDomain().getCodeSource().getLocation().toURI()).toRealPath();}catch(java.net.URISyntaxException bad){throw new IOException("Actual producing JAR unavailable",bad);}
        if(!Files.isRegularFile(producer)||!producer.toString().endsWith(".jar"))throw new NextflowProcess.Unavailable("Execute the actual packaged project JAR for YAP analysis and retain its exact identity with study results");Pin producerPin=pin(producer,1000000000,clock);
        Files.createDirectory(root.resolve("home"));Path workspace=Files.createDirectory(root.resolve("workspace"));Files.createDirectory(root.resolve("processes"));Path inputs=Files.createDirectory(root.resolve("inputs"));
        Files.writeString(root.resolve("WARNINGS.md"),"YAP ORIGINAL COMMAND EXECUTION IN PROGRESS\n\nNo complete cohort is admitted without COMPLETED.json.\n\n"+Yap168ToolsCli.ACTION+"\n",StandardCharsets.UTF_8,StandardOpenOption.CREATE_NEW);
        engine.capture(mapper.binding(),inputs.resolve("bismark-runtime-binding.json"));engine.capture(mapper.binding().getParent().resolve("COMPLETED.json"),inputs.resolve("bismark-setup-COMPLETED.json"));
        engine.capture(runtime.binding(),inputs.resolve("yap-runtime-binding.json"));engine.capture(runtime.root().resolve("COMPLETED.json"),inputs.resolve("yap-setup-COMPLETED.json"));engine.capture(runtime.root().resolve("INSTALLED-INVENTORY.json"),inputs.resolve("yap-installed-inventory.json"));
        Path genome=Files.createDirectory(workspace.resolve("genome"));engine.reference=engine.capture(request.reference(),genome.resolve("reference.fa"));Path fai=Path.of(engine.reference+".fai");FastaIndexes.build(engine.reference).write(fai);
        for(var sequence:new FastaSequenceIndex(fai)) {
            clock.run();if(sequence.getSize()>request.limits().contigBases())throw new IOException("Whole reference contig exceeds declared capacity");
            engine.dictionary.addSequence(new SAMSequenceRecord(sequence.getContig(),Math.toIntExact(sequence.getSize())));engine.chromosomes.put(sequence.getContig(),sequence.getSize());
        }
        if(engine.chromosomes.isEmpty())throw new IOException("Empty reference is not a complete declared genome");
        engine.sizes=engine.capture(request.chromosomeSizes(),inputs.resolve("chromosome.sizes"));engine.checkChromosomes();
        var reads=new ArrayList<List<Path>>();int cellIndex=0;
        // Capture every original input before launching the first analysis stage.
        for(var cell:request.cells()) {
            String prefix=String.format(Locale.ROOT,"cell-%06d",++cellIndex);
            reads.add(List.of(engine.capture(cell.read1(),inputs.resolve(prefix+"-R1"+(BismarkFastqs.gzip(cell.read1())?".fq.gz":".fq"))),engine.capture(cell.read2(),inputs.resolve(prefix+"-R2"+(BismarkFastqs.gzip(cell.read2())?".fq.gz":".fq")))));
        }
        engine.contactDriver=root.resolve("original-contacts.py");Files.write(engine.contactDriver,Yap168Runtime.asset("original_contacts.py"),StandardOpenOption.CREATE_NEW);engine.driverPin=pin(engine.contactDriver,1048576,clock);
        engine.verifyInputs();engine.probes();engine.run("genome-preparation",List.of(mapper.perl().toString(),mapper.bismark().resolve("bismark_genome_preparation").toString(),engine.flag(),"--path_to_bowtie",mapper.aligner().toString(),genome.toString()),workspace);
        var results=new ArrayList<Object>();cellIndex=0;
        for(var cell:request.cells()) {
            clock.run();String id=String.format(Locale.ROOT,"cell-%06d",cellIndex+1);Path cellRoot=Files.createDirectory(workspace.resolve(id));
            Path fastq=Files.createDirectory(cellRoot.resolve("fastq")),bam=Files.createDirectory(cellRoot.resolve("bam")),allc=Files.createDirectory(cellRoot.resolve("allc"));Files.createDirectory(bam.resolve("temp"));
            End first=engine.end(reads.get(cellIndex).get(0),id+"-R1",true,request.read1(),fastq,bam,genome);End second=engine.end(reads.get(cellIndex).get(1),id+"-R2",false,request.read2(),fastq,bam,genome);
            Mapped finalBam=engine.merge(List.of(first.deduplicated,second.deduplicated),bam.resolve(id+(request.twoPass()?".mC.bam":".final.bam")),cellRoot);
            if(request.twoPass())engine.run("index-methylome",List.of(engine.samtools(),"index",finalBam.bam.toString()),cellRoot);
            Path methylome=allc.resolve(id+".allc.tsv.gz");
            engine.run("bam-to-allc",List.of(runtime.program("methylome_python").toString(),"-B","-m","ALLCools","bam-to-allc","--bam_path",finalBam.bam.toString(),"--reference_fasta",engine.reference.toString(),"--output_path",methylome.toString(),"--cpu","1","--num_upstr_bases",Integer.toString(request.upstream()),"--num_downstr_bases",Integer.toString(request.downstream()),"--compress_level",Integer.toString(request.compression()),"--save_count_df"),cellRoot);
            // ALLCools1.0.8 does not wait/check every internal mpileup Popen.
            // Run its exact command independently on immutable inputs and demand
            // a successful full stream, rather than admitting a silent prefix.
            var pileup=engine.run("audit-original-mpileup",List.of(engine.samtools(),"mpileup","-Q","20","-q","10","-B","-f",engine.reference.toString(),finalBam.bam.toString()),cellRoot);
            var methylation=Yap168Outputs.allc(methylome,engine.chromosomes,request.limits(),clock);
            Path countFile=Path.of(methylome+".count.csv");Pin countPin=pin(countFile,request.limits().fileBytes(),clock);pin(Path.of(methylome+".tbi"),request.limits().fileBytes(),clock);
            var result=new LinkedHashMap<String,Object>();result.put("cell_id",cell.id());result.put("internal_file_id",id);result.put("read1",first.result);result.put("read2",second.result);result.put("methylome_bam",engine.relative(finalBam.bam));result.put("methylome_bam_population",BismarkBams.summary(finalBam.inspected));result.put("allc",engine.relative(methylome));result.put("allc_population",Yap168Outputs.summary(methylation));result.put("allc_context_count_csv",Map.of("path",engine.relative(countFile),"pin",countPin));result.put("independent_complete_mpileup_stdout",engine.relative(pileup.stdout()));
            if(request.twoPass()) {
                Path hic=Files.createDirectory(cellRoot.resolve("hic"));Mapped combined=engine.merge(List.of(first.sorted,second.sorted),bam.resolve(id+".3C.bam"),cellRoot);Path named=bam.resolve(id+".3C.sorted.bam");
                engine.run("name-sort-pre-picard-contact-input",List.of(engine.samtools(),"sort","-n","-o",named.toString(),combined.bam.toString()),cellRoot);Mapped names=engine.inspect(named,combined.inspected.records());if(names.inspected.records()!=combined.inspected.records())throw new IOException("Source name sort changed whole pre-Picard contact population");
                Path contact=hic.resolve(id+".3C.contact.tsv.gz");var sourceProfile=object(SimpleJson.parse(utf8(Yap168ToolsCli.splitAsset("PROFILES.json"))));String moduleSha=text(sourceProfile.get("original_module_sha256"));
                engine.run("original-contact-caller",List.of(runtime.program("methylome_python").toString(),"-B",engine.contactDriver.toString(),"--module",runtime.program("source").resolve("cemba_data/mapping/m3c/__init__.py").toString(),"--module-sha256",moduleSha,"--bam",named.toString(),"--output",contact.toString(),"--chromosome-sizes",engine.sizes.toString(),"--min-gap",Long.toString(request.gap())),cellRoot);
                var contacts=Yap168Outputs.contacts(contact,engine.chromosomes,request.gap(),request.limits(),clock);Map<String,Long> counts=engine.contactCounts(Path.of(contact.toString().substring(0,contact.toString().length()-3)+".counts.txt"));
                if(Math.addExact(counts.get("CisLongContact"),counts.get("TransContact"))!=contacts.rows())throw new IOException("Whole source contact row population differs from original category counts");
                result.put("pre_picard_name_sorted_bam",engine.relative(named));result.put("contacts",engine.relative(contact));result.put("contact_population",Yap168Outputs.summary(contacts));result.put("original_contact_counts",counts);
                if(contacts.rows()==0)engine.warnings.add(cell.id()+": zero source contacts. Inspect original name grammar, Pandas chromosome-index inference and source split tables; no identifiers or anchors were repaired.");
            }else {
                String context=request.upstream()==0?"CGN":"HCGN";Path directory=Files.createDirectory(cellRoot.resolve("allc-"+context)),prefix=directory.resolve(id);
                engine.run("extract-source-cpg",List.of(runtime.program("methylome_python").toString(),"-B","-m","ALLCools","extract-allc","--strandness","merge","--allc_path",methylome.toString(),"--output_prefix",prefix.toString(),"--mc_contexts",context,"--chrom_size_path",engine.sizes.toString()),cellRoot);
                Path merged=Path.of(prefix+"."+context+"-Merge.allc.tsv.gz");var extracted=Yap168Outputs.allc(merged,engine.chromosomes,request.limits(),clock);pin(Path.of(merged+".tbi"),request.limits().fileBytes(),clock);
                result.put("source_cpg_context",context);result.put("merged_cpg_allc",engine.relative(merged));result.put("merged_cpg_population",Yap168Outputs.summary(extracted));
            }
            if(methylation.rows()==0)engine.warnings.add(cell.id()+": zero source methylome rows are not biological absence or passed cell QC.");results.add(result);cellIndex++;
        }
        runtime.verify(clock);mapper.verify(clock);engine.verifyInputs();if(!producerPin.equals(pin(producer,1000000000,clock)))throw new IOException("Actual producing JAR changed during complete YAP execution");
        if(!engine.driverPin.equals(pin(engine.contactDriver,1048576,clock)))throw new IOException("Packaged original-contact adapter changed during cohort execution");
        engine.warnings.add("Inputs are the entire declared already-demultiplexed cell FASTQ cohort. Demultiplexing, biological cell identity and assay QC are not inferred. No P061 cell/contact cutoff is imposed by this mapping operation.");
        engine.warnings.add("Original CEMBA source two-pass template uses Bowtie1; the Methods name Bowtie2. Selected engine basis: "+request.engineBasis()+"; exact supported context: "+request.aligner()+". Paper patch identities remain unresolved.");
        engine.warnings.add("Original names and literal read-length contact anchors are retained. Original Pandas chromosome-index inference and GNU-sort key/duplicate semantics remain authoritative. Contact source split tables are retained through its original keep_split_table API option.");
        if(request.bismark().equals("0.20.0"))engine.warnings.add("Original source tag0.20.0 mapper reports v0.19.1; both identities are retained.");
        engine.warnings.add("Complete ALLC/contact syntax, integer populations, BGZF/gzip integrity and source count reconciliation were checked. Methylation calls were not independently reconstructed; raw original outputs and a separately successful exact original mpileup stream are retained.");
        var provenance=new ArrayList<Object>();for(var file:engine.captured)provenance.add(Map.of("original_path",file.original.toString(),"captured",engine.relative(file.copy),"pin",file.identity.pin()));
        writeJson(root.resolve("INPUTS.json"),provenance);writeJson(root.resolve("CELLS.json"),results);writeJson(root.resolve("PRODUCER.json"),Map.of("actual_jar",producer.toString(),"actual_jar_pin",producerPin,"original_contact_driver_pin",engine.driverPin));
        writeJson(root.resolve("RUNTIME.json"),Map.of("bismark_binding",mapper.declaration(),"yap_binding",runtime.declaration(),"mode",request.mode(),"engine_basis",request.engineBasis(),"bismark_tag",request.bismark(),"aligner",request.aligner(),"saved_execution_history_authenticated",false));
        var limits=request.limits();writeJson(root.resolve("OUTPUTS.json"),manifest(tree(workspace,limits.process().fileCount(),limits.process().workspaceBytes(),limits.fileBytes(),clock)));
        Files.writeString(root.resolve("WARNINGS.md"),"\nCOMPLETE DECLARED ORIGINAL MAPPING COHORT\n\n"+String.join("\n",engine.warnings)+"\n",StandardCharsets.UTF_8,StandardOpenOption.APPEND);
        NextflowProcess.checkCapacity(root,limits.process(),8192,1);clock.run();
        writeJson(root.resolve("COMPLETED.json"),Map.of("status","COMPLETE_DECLARED_YAP168_MAPPING_COHORT","cells",results.size(),"mode",request.mode(),"original_upstream_executed",true,"demultiplexing_performed",false,"biological_QC_or_whole_paper_reproduced",false,"whole_goal_complete",false));
    }
    private static final class Engine {
        final Path root;final Yap168Request.Request request;final BismarkRuntime.Bound mapper;final Yap168Runtime.Bound runtime;final Runnable clock;final long started;
        final List<Captured> captured=new ArrayList<>();final List<String> warnings=new ArrayList<>();final SAMSequenceDictionary dictionary=new SAMSequenceDictionary();final Map<String,Long> chromosomes=new LinkedHashMap<>();
        long copiedBytes;int serial;Path reference,sizes,contactDriver;Pin driverPin;
        Engine(Path root,Yap168Request.Request request,BismarkRuntime.Bound mapper,Yap168Runtime.Bound runtime,Runnable clock,long started){this.root=root;this.request=request;this.mapper=mapper;this.runtime=runtime;this.clock=clock;this.started=started;}
        String relative(Path path){return root.relativize(path).toString().replace('\\','/');}
        String flag(){return request.aligner().startsWith("bowtie2-")?"--bowtie2":"--bowtie1";}
        String samtools()throws IOException{return runtime.program("samtools").toString();}
        Path capture(Path source,Path target)throws IOException {
            long maximum=Math.min(request.limits().fileBytes(),request.limits().inputBytes()-copiedBytes);Identity before=identity(source,maximum,clock);NextflowProcess.checkCapacity(root,request.limits().process(),before.pin().bytes(),1);
            long count=0;try(var input=Files.newInputStream(source);var output=Files.newOutputStream(target,StandardOpenOption.CREATE_NEW)){byte[] buffer=new byte[65536];for(int n;(n=input.read(buffer))>=0;){clock.run();count=Math.addExact(count,n);if(count>before.pin().bytes())throw new IOException("Whole original YAP input grew during capture");output.write(buffer,0,n);}}
            if(count!=before.pin().bytes()||!before.equals(identity(source,maximum,clock))||!before.pin().equals(pin(target,maximum,clock)))throw new IOException("Whole original YAP input changed during capture");copiedBytes=Math.addExact(copiedBytes,count);captured.add(new Captured(source,before,target));return target;
        }
        void verifyInputs()throws IOException{for(var file:captured)if(!file.identity.equals(identity(file.original,file.identity.pin().bytes(),clock))||!file.identity.pin().equals(pin(file.copy,file.identity.pin().bytes(),clock)))throw new IOException("Original or captured complete YAP input changed");}
        void checkChromosomes()throws IOException {
            var supplied=new LinkedHashMap<String,Long>();try(var reader=Files.newBufferedReader(sizes,StandardCharsets.UTF_8)){for(String line;(line=reader.readLine())!=null;){clock.run();if(line.length()>request.limits().characters())throw new IOException("Chromosome-size line exceeds capacity");String[] row=line.split("\t",-1);if(row.length!=2||!row[1].matches("[1-9][0-9]*")||supplied.putIfAbsent(row[0],Long.parseLong(row[1]))!=null)throw new IOException("Require complete unique two-column chromosome sizes");}}
            if(!new ArrayList<>(supplied.entrySet()).equals(new ArrayList<>(chromosomes.entrySet())))throw new IOException("Chromosome sizes must match the entire ordered original FASTA dictionary; no omitted contigs or identifier repair");
        }
        NextflowProcess.Result run(String label,List<String> argv,Path cwd)throws IOException{return run(label,argv,cwd,0);}
        NextflowProcess.Result run(String label,List<String> argv,Path cwd,int expected)throws IOException {
            if(expected!=0&&!label.equals("probe-picard"))throw new IOException("Only the original Picard informational version probe may declare a nonzero expected exit");
            clock.run();long remaining=request.limits().wall()-(System.nanoTime()-started)/1000000;var p=request.limits().process();if(remaining<1)throw new IOException("Whole YAP wall capacity exceeded");
            var limits=new NextflowProcess.Limits(Math.min(remaining,p.wallMillis()),p.addressSpaceBytes(),p.cpuSeconds(),p.fileBytes(),p.openFiles(),p.workspaceBytes(),p.fileCount(),p.processes(),p.threads(),p.sampledRssBytes(),p.monitorMillis());
            Path record=root.resolve("processes").resolve(String.format(Locale.ROOT,"%06d-%s",++serial,label));NextflowProcess.Check integrity=()->{if(!pin(runtime.binding(),1048576,clock).equals(runtime.bindingPin())||!pin(mapper.binding(),1048576,clock).equals(mapper.bindingPin()))throw new IOException("Admitted runtime binding changed during execution");};
            NextflowProcess.Result result;
            try{result=expected==0?NextflowProcess.executeSessionEnvironment(argv,runtime.environment(root,mapper),record,cwd,root,limits,integrity,clock):NextflowProcess.executeInformationalProbe(argv,runtime.environment(root,mapper),record,cwd,root,limits,integrity,clock,expected);}
            catch(NextflowProcess.UnexpectedExit failure){if(label.startsWith("probe-"))throw new NextflowProcess.Unavailable("Original YAP runtime prerequisite probe failed; skip dependent analysis and inspect "+failure.work+": "+failure.getMessage());throw new IOException("Original YAP stage failed: "+label+" (exit"+failure.exitCode+"); inspect "+failure.work,failure);}
            if(result.exitCode()!=expected){if(label.startsWith("probe-"))throw new NextflowProcess.Unavailable("Original YAP runtime version/load prerequisite failed; skip analysis and inspect "+result.work());throw new IOException("Original YAP stage failed: "+label+"; inspect "+result.work());}return result;
        }
        void version(String label,List<String> argv,String pattern,int exit)throws IOException {
            var result=run("probe-"+label,argv,root.resolve("workspace"),exit);String report=utf8(bytes(result.stdout(),1048576))+utf8(bytes(result.stderr(),1048576));if(!Pattern.compile(pattern,Pattern.MULTILINE).matcher(report).find())throw new IOException("Exact original runtime banner unavailable: "+label);
        }
        void probes()throws IOException {
            version("bismark",List.of(mapper.perl().toString(),mapper.bismark().resolve("bismark").toString(),"--version"),"^\\s*Bismark Version:\\s*v?"+Pattern.quote(text(object(BismarkRuntime.profiles().get("bismark-"+request.bismark())).get("reported_mapper_version")))+"\\s*$",0);
            String engine=request.aligner().startsWith("bowtie2-")?"bowtie2":"bowtie",version=request.aligner().substring(request.aligner().lastIndexOf('-')+1);version("aligner",List.of(mapper.aligner().resolve(engine).toString(),"--version"),"^[^\\r\\n]+ version "+Pattern.quote(version)+"\\s*$",0);
            version("cutadapt",List.of(runtime.program("cutadapt_python").toString(),"-B","-m","cutadapt","--version"),"^2\\.10\\s*$",0);
            version("picard",List.of(runtime.program("java").toString(),"-Xmx128m","-XX:ActiveProcessorCount=1","-jar",runtime.program("picard").toString(),"MarkDuplicates","--version"),"Version:3\\.0\\.0\\s*$",1);
            version("samtools",List.of(samtools(),"--version"),"^samtools 1\\.9\\s*$",0);for(String program:List.of("bgzip","tabix"))version(program,List.of(runtime.program(program).toString(),"--version"),"\\(htslib\\) 1\\.9\\s*$",0);
            version("bedtools",List.of(runtime.program("bedtools").toString(),"--version"),"^bedtools v2\\.30\\.0\\s*$",0);
            for(String python:List.of("cutadapt_python","methylome_python"))version(python,List.of(runtime.program(python).toString(),"-B","--version"),"^Python 3\\.8\\.18\\s*$",0);
            version("allcools",List.of(runtime.program("methylome_python").toString(),"-B","-m","ALLCools","--version"),"^1\\.0\\.8\\s*$",0);
            run("probe-selected-command-imports",List.of(runtime.program("methylome_python").toString(),"-B","-c","import ALLCools._bam_to_allc, ALLCools._extract_allc; from ALLCools.__main__ import validate_environment; validate_environment()"),root.resolve("workspace"));
        }
        Mapped inspect(Path file,long maximum)throws IOException{return new Mapped(file,BismarkBams.inspect(file,dictionary,Math.min(maximum,request.limits().alignments()),clock),null);}
        Path unique(Path directory,String glob)throws IOException {
            var found=new ArrayList<Path>();try(var stream=Files.newDirectoryStream(directory,glob)){for(Path file:stream)found.add(file);}if(found.size()!=1||!Files.isRegularFile(found.get(0),LinkOption.NOFOLLOW_LINKS))throw new IOException("Missing/ambiguous entire source output "+glob+" in "+directory);return found.get(0);
        }
        Mapped map(Path fastq,boolean pbat,boolean unmapped,long expected,Path output,Path genome)throws IOException {
            Files.createDirectory(output);var argv=new ArrayList<>(List.of(mapper.perl().toString(),mapper.bismark().resolve("bismark").toString(),flag(),"--bam","--path_to_bowtie",mapper.aligner().toString(),"--samtools_path",mapper.samtools().toString(),"-o",output.toString(),"--temp_dir",output.toString()));if(pbat)argv.add("--pbat");if(unmapped)argv.add("-un");argv.add(genome.toString());argv.add(fastq.toString());run("bismark-map",argv,output);
            Path report=unique(output,"*SE_report.txt");var match=Pattern.compile("(?m)^Sequences analysed in total:\\s*(\\d+)\\s*$").matcher(utf8(bytes(report,5000000)));if(!match.find()||Long.parseLong(match.group(1))!=expected||match.find())throw new IOException("Whole original mapping report differs from complete upstream FASTQ population");
            Mapped result=inspect(unique(output,"*.bam"),expected);return new Mapped(result.bam,result.inspected,unmapped?unique(output,"*unmapped_reads.fq.gz"):null);
        }
        Mapped merge(List<Mapped> inputs,Path output,Path cwd)throws IOException {
            var argv=new ArrayList<>(List.of(samtools(),"merge","-f",output.toString()));long records=0;for(var input:inputs){argv.add(input.bam.toString());records=Math.addExact(records,input.inspected.records());}run("source-merge",argv,cwd);Mapped result=inspect(output,records);if(result.inspected.records()!=records)throw new IOException("Original merge changed the complete contributing alignment population");return result;
        }
        End end(Path original,String stem,boolean pbat,Yap168Request.Trim parameters,Path fastq,Path bam,Path genome)throws IOException {
            var first=run("cutadapt-adapter",List.of(runtime.program("cutadapt_python").toString(),"-B","-m","cutadapt","--report=minimal","-a",parameters.adapter(),original.toString()),fastq);
            Path trimmed=fastq.resolve(stem+".trimmed.fq.gz");var second=run("cutadapt-quality-fixed-cuts",List.of(runtime.program("cutadapt_python").toString(),"-B","-m","cutadapt","--report=minimal","-O","6","-q","20","-u",Long.toString(parameters.left()),"-u","-"+parameters.right(),"-m","30","-o",trimmed.toString(),first.stdout().toString()),fastq);
            var adapter=Yap168Outputs.trim(first.stderr(),request.limits().reads());var trimmedStats=Yap168Outputs.trim(second.stdout(),request.limits().reads());if(adapter.output()!=trimmedStats.input())throw new IOException("Complete two-stage Cutadapt populations disagree");
            if(adapter.warning()||trimmedStats.warning())warnings.add(stem+": original Cutadapt2.10 emitted WARN (adjacent-base adapter warning). Inspect the full original Cutadapt ledgers and supplied adapter; source records/settings remain unchanged.");
            Mapped mapped=map(trimmed,pbat,request.twoPass(),trimmedStats.output(),bam.resolve(stem+"-pass1"),genome);var result=new LinkedHashMap<String,Object>();result.put("layout",pbat?"SINGLE_PBAT":"SINGLE_DIRECTIONAL");result.put("input_reads",adapter.input());result.put("trimmed_reads",trimmedStats.output());result.put("trimmed_fastq",relative(trimmed));result.put("first_pass",BismarkBams.summary(mapped.inspected));result.put("first_pass_bam",relative(mapped.bam));
            result.put("cutadapt_status",Map.of("adapter",adapter.status(),"quality_fixed_cuts",trimmedStats.status()));
            if(request.twoPass()) {
                Path split=bam.resolve(stem+".unmapped.split.fq.gz");var limits=request.limits();var splitLimits=new Yap168ReadSplitter.Limits(limits.reads(),limits.decodedFastqBytes(),limits.fragments(),Math.min(limits.fileBytes(),limits.decodedFastqBytes()),limits.characters());
                var splitStats=Yap168ReadSplitter.split(mapped.unmapped,split,true,request.split(),splitLimits,clock);NextflowProcess.checkCapacity(root,limits.process(),0,0);pin(split,limits.fileBytes(),clock);
                Mapped remapped=map(split,pbat,false,splitStats.emittedRecords(),bam.resolve(stem+"-pass2"),genome);result.put("split_reads",splitStats.inputReads());result.put("split_fragments",splitStats.emittedRecords());result.put("split_fastq",relative(split));result.put("second_pass",BismarkBams.summary(remapped.inspected));result.put("second_pass_bam",relative(remapped.bam));
                if(splitStats.emptyFragments()>0||splitStats.headersWithBlanks()>0)warnings.add(stem+": original splitting emitted empty fragments or full headers with blanks. They were retained literally; inspect source parameters and downstream name handling.");mapped=merge(List.of(mapped,remapped),bam.resolve(stem+".two_mapping.bam"),bam);
            }
            Path filtered=bam.resolve(stem+".filter.bam");run("mapq10-filter",List.of(samtools(),"view","-b","-h","-q","10","-o",filtered.toString(),mapped.bam.toString()),bam);Mapped filter=inspect(filtered,mapped.inspected.records());Path sorted=bam.resolve(stem+".sorted.bam");run("coordinate-sort",List.of(samtools(),"sort","-o",sorted.toString(),filtered.toString()),bam);Mapped before=inspect(sorted,filter.inspected.records());if(before.inspected.records()!=filter.inspected.records())throw new IOException("Coordinate sort changed complete filtered population");
            Path dedup=bam.resolve(stem+".deduped.bam"),metrics=bam.resolve(stem+".deduped.matrix.txt");
            run("picard-deduplicate-end",List.of(runtime.program("java").toString(),"-Xmx"+request.limits().picardHeapMb()+"m","-XX:ActiveProcessorCount=1","-jar",runtime.program("picard").toString(),"MarkDuplicates","I="+sorted,"O="+dedup,"M="+metrics,"REMOVE_DUPLICATES=true","TMP_DIR="+bam.resolve("temp")),bam);
            Mapped after=inspect(dedup,before.inspected.records());pin(metrics,request.limits().fileBytes(),clock);result.put("before_picard",BismarkBams.summary(before.inspected));result.put("after_picard",BismarkBams.summary(after.inspected));result.put("pre_picard_coordinate_bam",relative(before.bam));result.put("deduplicated_bam",relative(after.bam));result.put("picard_metrics",relative(metrics));return new End(before,after,result);
        }
        Map<String,Long> contactCounts(Path file)throws IOException {
            var counts=new LinkedHashMap<String,Long>();for(String line:utf8(bytes(file,1048576)).lines().toList()){String[] row=line.split(",",-1);if(row.length!=2||!row[1].matches("0|[1-9][0-9]*")||counts.putIfAbsent(row[0],Long.parseLong(row[1]))!=null)throw new IOException("Invalid complete original contact category counts");}
            if(!counts.keySet().equals(Set.of("CisShortContact","CisLongContact","TransContact")))throw new IOException("Missing original contact categories");return counts;
        }
    }
}
