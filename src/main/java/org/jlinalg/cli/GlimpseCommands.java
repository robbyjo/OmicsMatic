/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;

/** Literal original commands; no shell, inferred identity, edition or numeric rounding. */
final class GlimpseCommands {
    private GlimpseCommands() { }
    record Inputs(Path reference,Path likelihoods,List<Path> alignments,Path map,Path fasta,Path ploidy,Path initialization) {
        Inputs { alignments=List.copyOf(alignments); }
    }
    private static List<String> base(GlimpseRuntime.Bound runtime,String role,GlimpseRequest.Settings settings)throws IOException {
        var args=new ArrayList<>(runtime.command(role));args.addAll(List.of("--seed",Long.toString(settings.seed()),
                runtime.edition().equals("1.1.1")?"--thread":"--threads",Integer.toString(settings.threads())));return args;
    }
    private static void options(List<String> args,Map<String,String> values) {
        for(var entry:new TreeMap<>(values).entrySet()) { args.add("--"+entry.getKey());if(!entry.getValue().isEmpty())args.add(entry.getValue()); }
    }
    private static void map(List<String> args,Path map) { if(map!=null)args.addAll(List.of("--map",map.toString())); }
    static List<String> chunk(GlimpseRuntime.Bound runtime,GlimpseRequest.Task task,Inputs in,Path out)throws IOException {
        var args=base(runtime,"chunk",task.settings());
        args.addAll(List.of("--input",in.reference.toString(),"--region",task.contig(),"--output",out.toString()));
        if(runtime.edition().equals("2.0.1")) { args.add("--"+task.settings().chunkMode().toLowerCase(Locale.ROOT));map(args,in.map);args.addAll(List.of("--sparse-maf",task.settings().sparseMaf())); }
        options(args,task.settings().chunk());return List.copyOf(args);
    }
    static List<String> split(GlimpseRuntime.Bound runtime,GlimpseRequest.Task task,Inputs in,GlimpseChunks.Chunk chunk,Path prefix)throws IOException {
        if(!runtime.edition().equals("2.0.1"))throw new IOException("Only original GLIMPSE2 uses split_reference");
        var args=base(runtime,"split_reference",task.settings());
        args.addAll(List.of("--reference",in.reference.toString(),"--input-region",chunk.input().literal(),"--output-region",chunk.output().literal(),
                "--sparse-maf",task.settings().sparseMaf(),"--output",prefix.toString()));map(args,in.map);
        if(task.settings().keepMonomorphic())args.add("--keep-monomorphic-ref-sites");return List.copyOf(args);
    }
    static Path splitFile(Path prefix,GlimpseChunks.Chunk chunk,Path ownedRoot)throws IOException {
        Path path=Path.of(prefix+"_"+chunk.contig()+"_"+chunk.input().start()+"_"+chunk.input().end()+".bin").toAbsolutePath().normalize();
        if(chunk.contig().indexOf('\\')>=0||!path.startsWith(ownedRoot)||!path.getParent().equals(prefix.getParent()))
            throw new NextflowProcess.Unavailable("Original GLIMPSE2 embeds the literal contig in split filenames; this contig cannot form a safe flat filename. Skip this runtime analysis without renaming contigs");
        return path;
    }
    static List<String> phase(GlimpseRuntime.Bound runtime,GlimpseRequest.Task task,Inputs in,GlimpseChunks.Chunk chunk,
                              Path binaryReference,Path bamList,Path output)throws IOException {
        var args=base(runtime,"phase",task.settings());boolean one=runtime.edition().equals("1.1.1"),direct=one||binaryReference==null;var settings=task.settings();
        args.addAll(List.of("--reference",(direct?in.reference:binaryReference).toString(),"--samples-file",in.ploidy.toString(),"--output",output.toString()));
        if(direct) {
            args.addAll(List.of("--input-region",chunk.input().literal(),"--output-region",chunk.output().literal()));map(args,in.map);
            if(!one)args.addAll(List.of("--sparse-maf",settings.sparseMaf()));
        }
        if(one) {
            args.addAll(List.of("--input",in.likelihoods.toString()));
            if(settings.excludeMatchingReference())args.add("--ban-repeated-sample-names");
        } else if(task.target().kind()==GlimpseRequest.TargetKind.LIKELIHOODS)args.addAll(List.of("--input-gl",in.likelihoods.toString()));
        else {
            if(in.alignments.size()==1)args.addAll(List.of("--bam-file",in.alignments.get(0).toString(),"--ind-name",task.target().samples().get(0).id()));
            else args.addAll(List.of("--bam-list",Objects.requireNonNull(bamList).toString()));
            if(in.fasta!=null)args.addAll(List.of("--fasta",in.fasta.toString()));options(args,settings.readFilters());
        }
        if(task.target().kind()==GlimpseRequest.TargetKind.LIKELIHOODS) {
            if(settings.likelihoodField().equals("GL"))args.add(one?"--input-GL":"--input-field-gl");
            if(settings.imputeReferenceOnly())args.add("--impute-reference-only-variants");
            if(settings.useGlIndels())args.add("--use-gl-indels");
        }
        if(!one&&settings.keepMonomorphic())args.add("--keep-monomorphic-ref-sites");
        if(in.initialization!=null)args.addAll(List.of(one?"--init-pool":"--state-list",in.initialization.toString()));
        options(args,settings.phase());return List.copyOf(args);
    }
    static List<String> ligate(GlimpseRuntime.Bound runtime,GlimpseRequest.Settings settings,Path manifest,Path output)throws IOException {
        var args=base(runtime,"ligate",settings);args.addAll(List.of("--input",manifest.toString(),"--output",output.toString()));return List.copyOf(args);
    }
    static List<String> solve(GlimpseRuntime.Bound runtime,GlimpseRequest.Settings settings,Path input,Path output)throws IOException {
        if(!runtime.edition().equals("1.1.1"))throw new IOException("GLIMPSE2 ligation already supplies phased GT and GP; it has no sample --solve stage");
        var args=base(runtime,"sample",settings);args.addAll(List.of("--input",input.toString(),"--solve","--output",output.toString()));return List.copyOf(args);
    }
}
