/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.BufferedReader;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.NextflowFiles.*;

/** Original whole task stages under owned process guards; cohort admission remains the caller's responsibility. */
final class GlimpseStages {
    private GlimpseStages() { }
    record Prepared(GlimpseRequest.Task task,GlimpseCommands.Inputs inputs,GlimpseVariantPreflight.Inspection reference,
                    GlimpseExpectedMarkers.Result expected,Path directory) { }
    record Stage(String name,List<String> command,NextflowProcess.Result process) { Stage { command=List.copyOf(command); } }
    record Result(Path finalBcf,GlimpseOutput.Report output,GlimpseChunks.Plan chunks,List<Stage> stages,List<String> warnings) {
        Result { stages=List.copyOf(stages);warnings=List.copyOf(warnings); }
    }
    static Result execute(Prepared prepared,GlimpseRuntime.Bound runtime,Path cohortRoot,GlimpseRequest.Limits limits,
                          NextflowProcess.Check integrity,Runnable cancellation)throws IOException {
        GlimpseRuntime.requireHost();directory(cohortRoot);directory(prepared.directory);
        if(!prepared.directory.startsWith(cohortRoot)||cohortRoot.startsWith(runtime.root())||runtime.root().startsWith(cohortRoot))
            throw new IOException("GLIMPSE stages require owned directories outside the separately installed runtime");
        if(prepared.expected.expected().records()==0)throw new IOException("No complete declared source-eligible imputation population; no biological absence claimed");
        var engine=new Engine(prepared,runtime,cohortRoot,limits,integrity,cancellation);var task=prepared.task;var inputs=prepared.inputs;
        boolean one=runtime.edition().equals("1.1.1"),binary=!one&&(task.target().kind()==GlimpseRequest.TargetKind.READS||task.settings().imputeReferenceOnly());
        Path chunkFile=prepared.directory.resolve("chunks.txt");
        engine.run("chunk",GlimpseCommands.chunk(runtime,task,inputs,chunkFile));
        var plan=GlimpseChunks.read(chunkFile,runtime.edition(),new GlimpseChunks.Limits((int)Math.min(16000000,limits.fileBytes()),limits.chunks(),limits.lineCharacters()));
        int first=prepared.reference.firstPosition(),last=prepared.reference.lastPosition();long end=last,start=first;
        if(!one&&task.settings().chunkMode().equals("SEQUENTIAL")) {
            start=1;long originalLength=prepared.reference.header().contigLengths().getOrDefault(task.contig(),0L);
            end=Math.max(last,originalLength>0?originalLength:1248956422L);
        }
        plan.requireCoverage(new GlimpseChunks.Region(task.contig(),start,end),prepared.reference.biallelicRows());engine.freeze(chunkFile);
        Path bamList=null;
        if(task.target().kind()==GlimpseRequest.TargetKind.READS&&inputs.alignments().size()>1) {
            if(inputs.alignments().size()!=task.target().samples().size())throw new IOException("Complete BAM cohort and literal sample population differ");
            bamList=prepared.directory.resolve("literal-bam-cohort.txt");var text=new StringBuilder();
            for(int s=0;s<inputs.alignments().size();s++) {
                Path relative=prepared.directory.relativize(inputs.alignments().get(s));String token=relative.toString();
                if(token.chars().anyMatch(Character::isWhitespace))throw new NextflowProcess.Unavailable("Original BAM-list syntax cannot represent these captured relative paths; skip without renaming source identities");
                text.append(token).append('\t').append(task.target().samples().get(s).id()).append('\n');
            }
            engine.write(bamList,text.toString());
        }
        var phases=new ArrayList<Path>();
        for(var chunk:plan.chunks()) {
            cancellation.run();Path split=null;
            if(binary) {
                Path prefix=prepared.directory.resolve(String.format(Locale.ROOT,"reference-%06d",chunk.index()));
                split=GlimpseCommands.splitFile(prefix,chunk,cohortRoot);engine.run("split-reference",GlimpseCommands.split(runtime,task,inputs,chunk,prefix));
                if(!Files.isRegularFile(split,LinkOption.NOFOLLOW_LINKS)||Files.size(split)==0)throw new IOException("Original split_reference returned no complete binary; process exit alone is not success");engine.freeze(split);
            }
            Path phase=prepared.directory.resolve(String.format(Locale.ROOT,"phase-%06d.bcf",chunk.index()));
            engine.run("phase",GlimpseCommands.phase(runtime,task,inputs,chunk,split,bamList,phase));
            // Original BCF writers retain buffer sites; output-region is not a
            // core-only record filter. Ligation performs the original join.
            GlimpseOutput.inspect(phase,task,prepared.expected.expected(),chunk.input(),false,true,limits,cancellation);
            engine.freeze(phase);engine.freeze(Path.of(phase+".csi"));phases.add(phase);
        }
        Path manifest=prepared.directory.resolve("ordered-complete-phase-files.txt");var list=new StringBuilder();
        for(Path phase:phases)list.append(prepared.directory.relativize(phase)).append('\n');engine.write(manifest,list.toString());
        Path ligated=prepared.directory.resolve("original-ligated.bcf");engine.run("ligate",GlimpseCommands.ligate(runtime,task.settings(),manifest,ligated));
        var admitted=GlimpseOutput.inspect(ligated,task,prepared.expected.expected(),null,!one,true,limits,cancellation);engine.freeze(ligated);engine.freeze(Path.of(ligated+".csi"));
        Path result=ligated;
        if(one) {
            Path solved=prepared.directory.resolve("original-solved.bcf");engine.run("solve",GlimpseCommands.solve(runtime,task.settings(),ligated,solved));
            GlimpseOutput.inspect(solved,task,prepared.expected.expected(),null,true,false,limits,cancellation);engine.freeze(solved);engine.freeze(Path.of(solved+".csi"));
            result=prepared.directory.resolve("phased-genotypes-with-original-GP.bcf");
            GlimpsePosteriors.associate(solved,Path.of(solved+".csi"),ligated,Path.of(ligated+".csi"),result,Path.of(result+".csi"),GlimpseVariants.rawLimits(limits),GlimpseVariants.indexLimits(limits),cancellation);
            admitted=GlimpseOutput.inspect(result,task,prepared.expected.expected(),null,true,true,limits,cancellation);engine.freeze(result);engine.freeze(Path.of(result+".csi"));
            engine.warnings.add("GLIMPSE1 solved GT originally lacks GP/DS/HS. Final association copies the unchanged original ligated GP payload onto unchanged solved GT; all original stage files remain separate.");
        }
        if(binary)engine.warnings.add("GLIMPSE2 uses original split-reference binaries for READS or explicit impute-reference-only-variants:true. Reference map, sparse-MAF and interval choices are encoded at split time and are not overridden during phase.");
        else if(!one)engine.warnings.add("GLIMPSE2 LIKELIHOODS with impute-reference-only-variants:false uses the original direct VCF/BCF reference path. In original2.0.1 that path reads non-SNP likelihoods even with use-gl-indels:false; that flag only suppresses them in its binary-reference likelihood path. Review this original version limitation if non-SNPs are present; no values or scientific choices are silently repaired.");
        if(prepared.reference.skippedMonomorphic()>0)engine.warnings.add("Original source settings skipped "+prepared.reference.skippedMonomorphic()+" monomorphic reference sites using supplied AC/AN; all counts and original input files are preserved.");
        engine.verify();return new Result(result,admitted,plan,engine.stages,engine.warnings);
    }
    private static final class Engine {
        final Prepared prepared;final GlimpseRuntime.Bound runtime;final Path root;final GlimpseRequest.Limits limits;final NextflowProcess.Check integrity;final Runnable cancellation;
        final List<Stage> stages=new ArrayList<>();final List<String> warnings=new ArrayList<>();final Map<Path,Pin> fixed=new LinkedHashMap<>();final long started=System.nanoTime();
        final Map<String,String> environment;
        Engine(Prepared prepared,GlimpseRuntime.Bound runtime,Path root,GlimpseRequest.Limits limits,NextflowProcess.Check integrity,Runnable cancellation)throws IOException {
            this.prepared=prepared;this.runtime=runtime;this.root=root;this.limits=limits;this.integrity=integrity;this.cancellation=cancellation;
            Files.createDirectory(prepared.directory.resolve("processes"));Path home=Files.createDirectory(prepared.directory.resolve("home")),tmp=Files.createDirectory(prepared.directory.resolve("tmp"));
            environment=Map.of("PATH","/usr/bin:/bin","HOME",home.toString(),"TMPDIR",tmp.toString(),"LANG","C","LC_ALL","C","REF_PATH",home.resolve("local-reference-only/%s").toString(),"REF_CACHE",home.resolve("reference-cache-disabled/%s").toString());
        }
        void verify()throws IOException {
            cancellation.run();integrity.verify();runtime.verify(cancellation);
            for(var file:fixed.entrySet())if(!file.getValue().equals(pin(file.getKey(),limits.fileBytes(),cancellation)))throw new IOException("Previously completed original GLIMPSE stage changed");
            NextflowProcess.checkCapacity(root,limits.process(),0,0);
        }
        void freeze(Path path)throws IOException { fixed.put(path,pin(path,limits.fileBytes(),cancellation)); }
        void write(Path path,String text)throws IOException {
            byte[] raw=text.getBytes(StandardCharsets.UTF_8);NextflowProcess.checkCapacity(root,limits.process(),raw.length,1);
            if(raw.length>limits.fileBytes())throw new IOException("Complete original-stage manifest exceeds byte capacity");Files.write(path,raw,StandardOpenOption.CREATE_NEW);freeze(path);
        }
        void run(String name,List<String> command)throws IOException {
            long remaining=limits.wallMillis()-(System.nanoTime()-started)/1000000;if(remaining<1)throw new IOException("Whole original task wall capacity exceeded; no stage prefix admitted");
            var p=limits.process();var bounded=new NextflowProcess.Limits(Math.min(remaining,p.wallMillis()),p.addressSpaceBytes(),p.cpuSeconds(),p.fileBytes(),p.openFiles(),p.workspaceBytes(),p.fileCount(),p.processes(),p.threads(),p.sampledRssBytes(),p.monitorMillis());
            var result=NextflowProcess.executeSessionEnvironment(command,environment,prepared.directory.resolve("processes").resolve(String.format(Locale.ROOT,"%06d-%s",stages.size(),name)),prepared.directory,root,bounded,this::verify,cancellation);
            if(!result.ownedLiveAfterCleanup().isEmpty())throw new IOException("Original GLIMPSE left owned live processes after cleanup");stages.add(new Stage(name,command,result));
            messages(result.stdout(),name);messages(result.stderr(),name);
        }
        void messages(Path path,String stage)throws IOException {
            try(BufferedReader reader=Files.newBufferedReader(path,StandardCharsets.UTF_8)) {
                var line=new StringBuilder();long characters=0;
                for(int value;(value=reader.read())>=0;) {
                    cancellation.run();if(++characters>limits.fileBytes())throw new IOException("Original diagnostic log capacity exceeded");
                    if(value=='\n'||value=='\r') { message(line.toString(),stage);line.setLength(0); }
                    else { if(line.length()>=limits.lineCharacters())throw new IOException("Original diagnostic line exceeds native capacity");line.append((char)value); }
                }
                if(!line.isEmpty())message(line.toString(),stage);
            }
        }
        void message(String raw,String stage)throws IOException {
            String line=raw.replaceAll("\u001B\\[[0-9;]*m","");
            if(line.matches("(?i)^\\s*(?:\\*\\s*)?(?:\\[ERROR\\]|\\[E::[^]]*\\]|ERROR\\s*:|Error parsing command line arguments\\s*:).*"))
                throw new IOException("Original "+stage+" reported an error despite process exit zero: "+line);
            if(line.matches("(?i)^\\s*(?:\\*\\s*)?(?:\\[WARN(?:ING)?\\]|\\[W::[^]]*\\]|WARN(?:ING)?\\s*:).*")) {
                if(warnings.size()>=limits.reportRows())throw new IOException("Complete original warnings exceed report_rows; increase capacity without dropping warnings");warnings.add(stage+": "+line);
            }
        }
    }
}
