/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.*;
import java.io.IOException;
import java.nio.file.*;
import java.util.*;

final class HornetRemapAlign {
    static final Set<String> OPTIONS=Set.of("profile","reads","reads2","index","junction-list","threads","aligner-bin","samtools","timeout-seconds","out");
    static final String HELP="""
            hornet-remap align --profile r002-hisat2|p007-star --reads ALTERNATES.fq.gz [--reads2 MATE2.fq.gz]
              --index HISAT2_PREFIX_OR_STAR_DIRECTORY [--junction-list FILE] --out NEW
              [--threads N --aligner-bin PATH --samtools PATH --timeout-seconds N]
              R002 histone/DNase settings use HISAT2 2.2.1 with secondary alignments removed.
              P007 uses STAR 2.7.11b and requires the first-pass splice-junction paths in source order, one per line.
              Output remapped.name.bam is numerically name-sorted for filter. Supply the study index and
              matching junctions for study comparisons. Gzipped STAR reads also require zcat on PATH.
            """;
    private HornetRemapAlign() {}
    private static boolean gz(Path p) throws IOException {
        try (var in=Files.newInputStream(p)) { return in.read()==31 && in.read()==139; }
    }
    private static List<Path> junctions(Path file) throws IOException {
        var paths=new ArrayList<Path>();
        for (String line:Files.readAllLines(file)) {
            if (line.isBlank()) continue;
            Path p=file.getParent().resolve(line.strip()).normalize();
            if (!Files.isRegularFile(p)) throw new NoSuchFileException(p.toString());
            paths.add(p);
        }
        if (paths.isEmpty()) throw new IOException("Provide at least one first-pass junction file in --junction-list");
        return paths;
    }
    private static void index(Path index,boolean star) throws IOException {
        if (star) {
            for (String n:List.of("Genome","SA","SAindex","genomeParameters.txt"))
                if (!Files.isRegularFile(index.resolve(n))) throw new NoSuchFileException(index.resolve(n).toString());
        } else {
            String ext=Files.exists(Path.of(index+".1.ht2l")) ? ".ht2l" : ".ht2";
            for (int i=1;i<=8;i++) {
                Path p=Path.of(index+"."+i+ext);
                if (!Files.isRegularFile(p)) throw new NoSuchFileException(p.toString());
            }
        }
    }
    static void run(Map<String,String> opts,Path dir,Map<String,Object> manifest,List<String> warnings) throws Exception {
        String profile=FollowupSupport.required(opts,"profile");
        if (!Set.of("p007-star","r002-hisat2").contains(profile)) throw new IOException("Choose p007-star or r002-hisat2");
        boolean star=profile.equals("p007-star");
        Path index=Path.of(FollowupSupport.required(opts,"index")).toAbsolutePath().normalize();
        Path r1=HornetRemapFilter.input(opts,"reads");
        Path r2=opts.containsKey("reads2") ? HornetRemapFilter.input(opts,"reads2") : null;
        index(index,star);
        if (!star && opts.containsKey("junction-list")) throw new IOException("The R002 histone/DNase profile disables spliced alignment; use --junction-list with p007-star");
        List<Path> sj=star ? junctions(HornetRemapFilter.input(opts,"junction-list")) : List.of();
        int threads=FollowupSupport.integer(opts,"threads",1,1,1024);
        int timeout=FollowupSupport.integer(opts,"timeout-seconds",7200,1,604800);
        String t=Integer.toString(threads);
        String aligner=FollowupSupport.executable(opts.getOrDefault("aligner-bin",star ? "STAR" : "hisat2"));
        String sam=FollowupSupport.executable(opts.getOrDefault("samtools","samtools"));
        String version=HornetRemapProcess.version(aligner,dir,"aligner-version",timeout);
        String expected=star ? "2.7.11b" : "2.2.1";
        if (!version.contains(expected)) warnings.add("The study used "+expected+". The installed aligner reports "+version+". Preserve this edition difference when comparing results.");
        manifest.put("aligner_version",version);
        manifest.put("samtools_version",HornetRemapProcess.version(sam,dir,"samtools-version",timeout));
        Path scratch=Files.createDirectory(dir.resolve("alignment-work"));
        Path output=dir.resolve("remapped.name.bam");
        List<String> sort=List.of(sam,"sort","-n","-@",t,"-T",scratch.resolve("names").toString(),"-o",output.toString());

        if (star) {
            var cmd=new ArrayList<>(List.of(aligner,"--genomeDir",index.toString(),"--outFileNamePrefix",scratch.resolve("remapped_").toString(),
                    "--outSAMattributes","MD","NH","--outSAMtype","BAM","Unsorted","--runThreadN",t,
                    "--outFilterMultimapNmax","1","--limitSjdbInsertNsj","9000000","--limitGenomeGenerateRAM","250000000000"));
            boolean compressed=gz(r1);
            if (r2!=null && gz(r2)!=compressed) throw new IOException("Use the same compression for both STAR FASTQs");
            if (compressed) {
                manifest.put("zcat_version",HornetRemapProcess.version("zcat",dir,"zcat-version",timeout));
                cmd.addAll(List.of("--readFilesCommand","zcat"));
            }
            cmd.add("--sjdbFileChrStartEnd");sj.forEach(p->cmd.add(p.toString()));
            cmd.add("--readFilesIn");cmd.add(r1.toString());if (r2!=null) cmd.add(r2.toString());
            HornetRemapProcess.run(List.of(cmd),scratch,dir,"star",timeout);
            Path aligned=scratch.resolve("remapped_Aligned.out.bam");
            var byName=new ArrayList<>(sort);byName.add(aligned.toString());
            HornetRemapProcess.run(List.of(byName),scratch,dir,"name-sort",timeout);
            var sjInputs=new ArrayList<Map<String,String>>();
            for (Path path:sj) sjInputs.add(Map.of("path",path.toString(),"sha256",FollowupSupport.hash(path)));
            manifest.put("first_pass_junctions",sjInputs);
        } else {
            var cmd=new ArrayList<>(List.of(aligner,"-x",index.toString(),"-p",t,"--no-spliced-alignment","--no-discordant","--maxins","1000"));
            if (r2==null) cmd.addAll(List.of("-U",r1.toString()));
            else cmd.addAll(List.of("-1",r1.toString(),"-2",r2.toString()));
            var byName=new ArrayList<>(sort);byName.add("-");
            HornetRemapProcess.run(List.of(cmd,List.of(sam,"view","-u","-F","256","-"),
                    List.of(sam,"sort","-@",t,"-T",scratch.resolve("coordinate").toString(),"-O","BAM","-"),byName),
                    scratch,dir,"hisat-remap",timeout);
        }
        FollowupSupport.removeTree(scratch);
        long records=0,last=0;
        try(var reader=SamReaderFactory.makeDefault().validationStringency(ValidationStringency.SILENT).open(output)) {
            for (SAMRecord record:reader) {
                String q=record.getReadName();int sep=q.indexOf(':');
                if (sep<=0) throw new IOException("Aligner returned a non-Hornet read name "+q);
                long id=Long.parseLong(q.substring(0,sep));
                if (id<1 || id<last) throw new IOException("Aligner output has unordered Hornet serial "+q);
                last=id;records++;
            }
        }
        if (records==0) warnings.add("Remapping produced zero alignment records. Inspect the FASTQ headers, index and aligner logs before filtering.");
        manifest.put("remapped_alignment_records",records);manifest.put("profile",profile);manifest.put("reference_index",index.toString());
        manifest.put("reads_sha256",FollowupSupport.hash(r1));
        if (r2!=null) manifest.put("reads2_sha256",FollowupSupport.hash(r2));
    }
}
