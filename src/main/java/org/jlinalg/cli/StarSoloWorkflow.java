/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.attribute.PosixFilePermissions;
import java.util.*;
import java.util.stream.Collectors;
import static org.jlinalg.cli.NextflowFiles.*;
import static org.jlinalg.cli.StarSoloIo.*;

/** Genuine original STAR execution with complete original inputs and complete native MEX admission. */
final class StarSoloWorkflow {
    private StarSoloWorkflow() { }
    record Result(StarSoloRequest.Request request,StarSoloInputAudit.Staged input,StarSoloIndex.Index index,Map<String,Object> audit,List<String> warnings) { }
    static Result execute(Path requestFile,Path root,Runnable cancellation)throws IOException {
        linux();requireOutputPath(root.toString());
        byte[] requestBytes=bytes(requestFile,4194304);var request=StarSoloRequest.parse(object(NextflowParameters.parse(utf8(requestBytes),4194304,100000)));
        var budget=new Budget(root,request.capacity().workspaceBytes());try(var out=budget.output(root.resolve("request.json"))){out.write(requestBytes);}
        Path runtime=Files.createDirectory(root.resolve("runtime")).resolve("STAR");StarSoloIo.capture(request.binary(),runtime,request.capacity(),budget,cancellation);Files.setPosixFilePermissions(runtime,PosixFilePermissions.fromString("rwx------"));
        try(var notice=StarSoloWorkflow.class.getResourceAsStream("/org/jlinalg/sequence/starsolo/STAR-LICENSE.txt")){
            if(notice==null)throw new IOException("Packaged original STAR MIT notice is missing; no complete runtime capture admitted");byte[] originalNotice=notice.readNBytes(65537);if(originalNotice.length>65536)throw new IOException("Original STAR notice exceeds complete metadata capacity");try(var output=budget.output(root.resolve("runtime/STAR-LICENSE.txt"))){output.write(originalNotice);}
        }
        var environment=Map.of("PATH","/usr/bin:/bin","LC_ALL","C","LANG","C","OMP_NUM_THREADS",StarSoloRequest.argument(request.scientific().get("threads")));
        NextflowProcess.Check binaryCheck=()->{
            if(!pin(Path.of(request.binary().file()),request.capacity().fileBytes(),cancellation).equals(StarSoloRequest.BINARY)||!pin(runtime,request.capacity().fileBytes(),cancellation).equals(StarSoloRequest.BINARY)||!Files.isExecutable(runtime))throw new IOException("Exact original runtime identity/executability changed");
        };
        var version=NfcoreProcess.executeSession(List.of(runtime.toString(),"--version"),environment,root.resolve("version-process"),root,root,request.process(),binaryCheck,cancellation);
        if(!utf8(bytes(version.stdout(),1048576)).strip().equals(StarSoloRequest.VERSION))throw new IOException("Original runtime reported a different exact STAR version");
        var index=StarSoloIndex.capture(request,root,budget,cancellation);var input=StarSoloInputAudit.capture(request,root,budget,cancellation);
        var originals=artifacts(request);var staged=new TreeMap<Path,Pin>();
        for(String dir:List.of("captured-inputs","staged-inputs","index-metadata"))try(var files=Files.list(root.resolve(dir))){for(Path path:files.toList())staged.put(path,pin(path,request.capacity().fileBytes(),cancellation));}
        Pin originalRequest=new Pin(requestBytes.length,NextflowFiles.sha(requestBytes));
        NextflowProcess.Check integrity=()->{
            binaryCheck.verify();StarSoloIndex.verify(index,request,cancellation);
            if(!pin(requestFile,4194304,cancellation).equals(originalRequest)||!pin(root.resolve("request.json"),4194304,cancellation).equals(originalRequest))throw new IOException("Whole original scientific request changed during source execution");
            for(var original:originals){Path path=Path.of(original.file());require(path,"whole originally declared STARsolo input");if(!pin(path,request.capacity().fileBytes(),cancellation).equals(original.pin()))throw new IOException("Original full FASTQ/whitelist/junction/VCF changed during source execution: "+path);}
            for(var row:staged.entrySet())if(!pin(row.getKey(),request.capacity().fileBytes(),cancellation).equals(row.getValue()))throw new IOException("Captured/staged complete source input/index metadata changed");
        };
        Files.createDirectory(root.resolve("source"));var command=command(request,input,index,runtime,root);json(root.resolve("source-command.json"),Map.of("argv",command,"original_inputs_subsetted",false),budget);
        NfcoreProcess.executeSession(command,environment,root.resolve("source-process"),root,root,request.process(),integrity,cancellation);
        // Rebase the bounded native writer after genuine upstream outputs have been created.
        budget=new Budget(root,request.capacity().workspaceBytes());json(root.resolve("index-metadata/COMPLETE-INDEX-AFTER.json"),StarSoloIndex.record(index),budget);
        var audit=StarSoloOutputAudit.run(request,root,root.resolve("native-audit"),root,input.fragments(),index.dictionary(),cancellation);
        integrity.verify();var warnings=new ArrayList<>(input.warnings());
        for(var feature:object(audit.get("features")).entrySet()){
            var unassessable=object(object(object(feature.getValue()).get("source_summary")).get("unassessable_nonfinite_metrics"));
            if(!unassessable.isEmpty())warnings.add("UNASSESSABLE ORIGINAL QC METRICS ("+feature.getKey()+"): "+NextflowJson.json(unassessable)+". Source literal values are retained, including NaN/Inf; they are not zero or valid numeric evidence. Inspect the whole feature Summary.csv and original read/count denominators before interpretation. The native matrix counts must still be finite and nonnegative.");
        }
        if(request.cellFilter().equals("TopCells"))warnings.add("ORIGINAL TOPCELLS RANK/TIE BEHAVIOR: STAR2.7.11b uses a zero-based rank threshold and retains ties. TopCells N does not promise exactly N cells; TopCells 1 retained two cells in the independent source fixture. Use the actual complete filtered barcode population in native-audit/COMPLETED.json. Do not change N or discard source cells to force the requested cardinality.");
        if(text(object(request.scientific().get("wasp")).get("mode")).equals("SAMtag"))warnings.add("WASP TAGS ONLY: original built-in source tags are retained and counted, including absent tags. Missing vW is unassessable. No WASP or Picard duplicate filter is automatically applied; downstream filtering and interpretation remain separate explicit analyses.");
        warnings.add("SOURCE OMISSIONS AND CELL CALLS: every input fragment, literal identifier and original source output is retained. Unreported/ambiguous reads, barcode correction, UMI deduplication, cell calling and fractional multimapping estimates remain original STAR2.7.11b decisions; missing results provide no negative biological evidence. Inspect source logs, input-audit and every matrix/summary before interpretation. Historical paper versions/settings are not silently reproduced by this current release.");
        return new Result(request,input,index,audit,List.copyOf(warnings));
    }
    static List<StarSoloRequest.Artifact> artifacts(StarSoloRequest.Request request)throws IOException {
        var result=new ArrayList<StarSoloRequest.Artifact>();if(request.whitelist()!=null)result.add(request.whitelist());for(var lane:request.lanes()){result.add(lane.cdna1());if(lane.cdna2()!=null)result.add(lane.cdna2());if(lane.barcode()!=null)result.add(lane.barcode());}
        var junctions=StarSoloRequest.nullableArtifact(request.scientific().get("junctions"));var vcf=StarSoloRequest.nullableArtifact(object(request.scientific().get("wasp")).get("vcf"));if(junctions!=null)result.add(junctions);if(vcf!=null)result.add(vcf);return result;
    }
    static List<String> command(StarSoloRequest.Request request,StarSoloInputAudit.Staged input,StarSoloIndex.Index index,Path runtime,Path root)throws IOException {
        var s=request.scientific();var g=request.geometry();var a=object(s.get("alignment"));var command=new ArrayList<String>(List.of(runtime.toString(),"--genomeDir",index.directory().toString(),"--readFilesIn"));
        command.add(input.lanes().stream().map(l->l.cdna1().toString()).collect(Collectors.joining(",")));
        if(request.cdnaMates()==2)command.add(input.lanes().stream().map(l->l.cdna2().toString()).collect(Collectors.joining(",")));
        if(g.barcodeMate()==0)command.add(input.lanes().stream().map(l->l.barcode().toString()).collect(Collectors.joining(",")));
        command.addAll(List.of("--outFileNamePrefix",root.resolve("source")+"/","--outTmpDir",root.resolve("source/temporary").toString(),"--genomeLoad","NoSharedMemory","--soloType","CB_UMI_Simple"));
        add(command,"--runThreadN",s.get("threads"));add(command,"--runRNGseed",s.get("seed"));
        command.addAll(List.of("--soloCBwhitelist",input.whitelist()==null?"None":input.whitelist().toString(),"--soloCBstart",Integer.toString(g.cbStart()),"--soloCBlen",Integer.toString(g.cbLength()),"--soloUMIstart",Integer.toString(g.umiStart()),"--soloUMIlen",Integer.toString(g.umiLength()),"--soloBarcodeMate",Integer.toString(g.barcodeMate()),"--soloBarcodeReadLength",Integer.toString(g.barcodeReadLength())));
        command.add("--clip5pNbases");for(int n:g.clip5())command.add(Integer.toString(n));command.add("--clip3pNbases");for(int n:g.clip3())command.add(Integer.toString(n));
        for(var option:new TreeMap<>(Map.of("--soloStrand","strand","--soloCBmatchWLtype","barcode_match","--soloUMIdedup","umi_dedup","--soloUMIfiltering","umi_filtering","--twopassMode","two_pass")).entrySet())command.addAll(List.of(option.getKey(),text(s.get(option.getValue()))));
        command.add("--soloFeatures");command.addAll(request.features());command.add("--soloMultiMappers");command.addAll(strings(s.get("multimappers")));
        var cell=object(s.get("cell_filter"));command.addAll(List.of("--soloCellFilter",text(cell.get("mode"))));for(Object value:list(cell.get("parameters")))command.add(StarSoloRequest.argument(value));
        command.add("--outSAMtype");switch(text(a.get("format"))){case "None"->command.add("None");case "SAM"->command.add("SAM");case "BAM_Unsorted"->command.addAll(List.of("BAM","Unsorted"));default->command.addAll(List.of("BAM","SortedByCoordinate"));}
        command.add("--outSAMattributes");command.addAll(strings(a.get("attributes")));command.addAll(List.of("--alignEndsType",text(a.get("ends_type")),"--clipAdapterType",text(a.get("adapter_clipping"))));
        for(var option:new TreeMap<>(Map.of("--outFilterMultimapNmax","multimap_max","--outFilterScoreMin","score_min","--outFilterMatchNmin","match_min","--outFilterScoreMinOverLread","score_fraction","--outFilterMatchNminOverLread","match_fraction","--outSAMmapqUnique","unique_mapq","--alignIntronMin","intron_min","--alignIntronMax","intron_max")).entrySet())add(command,option.getKey(),a.get(option.getValue()));
        add(command,"--sjdbOverhang",s.get("sjdb_overhang"));if(input.junctions()!=null)command.addAll(List.of("--sjdbFileChrStartEnd",input.junctions().toString()));
        var wasp=object(s.get("wasp"));command.addAll(List.of("--waspOutputMode",text(wasp.get("mode"))));if(input.vcf()!=null)command.addAll(List.of("--varVCFfile",input.vcf().toString()));
        return List.copyOf(command);
    }
    private static void add(List<String> command,String key,Object value)throws IOException {command.add(key);command.add(StarSoloRequest.argument(value));}
    static void requireOutputPath(String root)throws IOException {
        if(!root.matches("/[A-Za-z0-9_./-]+"))throw new IOException("Original STAR generates shell-based multi-lane read diagnostics and cannot safely represent this owned output path. Choose a NEW canonical Linux output path using ASCII letters, digits, slash, underscore, dot and hyphen. Original input paths, biological identifiers and bytes are not renamed.");
    }
    static void linux()throws IOException {
        if(!System.getProperty("os.name").equals("Linux")||!Set.of("amd64","x86_64").contains(System.getProperty("os.arch")))throw new NextflowProcess.Unavailable("Exact original STAR2.7.11b source execution requires Linux x86_64 Java. Use the permitted unmodified Linux runtime or skip dependent source analysis. Saved native bundle verification is portable.");
        for(String name:List.of("/usr/bin/setsid","/usr/bin/prlimit"))if(!Files.isExecutable(Path.of(name)))throw new NextflowProcess.Unavailable("Missing/forbidden owned-process prerequisite "+name+"; install it separately where permitted or skip dependent STARsolo analysis");
    }
}
