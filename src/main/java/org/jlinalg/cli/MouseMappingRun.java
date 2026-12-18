/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

/** Source-bound P113 and P164 alignment workflows. */
final class MouseMappingRun {
    final Map<String,String> options;
    final Path dir, root, output;
    final Map<String,Object> manifest;
    final List<String> warnings;
    private final int timeout;
    private final List<AnalysisFileSupport.Pin> inputs = new ArrayList<>();
    private final Map<String,String> hashes = new LinkedHashMap<>();
    private final List<List<String>> commands = new ArrayList<>();

    MouseMappingRun(Map<String,String> options,Path root,Path dir,Path output,
                Map<String,Object> manifest,List<String> warnings) {
        this.options=options;
        this.root=root;
        this.dir=dir;
        this.output=output;
        this.manifest=manifest;
        this.warnings=warnings;
        timeout=FollowupSupport.integer(options,"timeout",86400,1,Integer.MAX_VALUE);
        manifest.put("source_sha256",hashes);
        manifest.put("commands",commands);
    }

    String required(String key) { return FollowupSupport.required(options,key); }

    AnalysisFileSupport.Pin track(String key,Path file) throws IOException {
        var p=AnalysisFileSupport.Pin.read(file.toAbsolutePath().normalize());
        inputs.add(p);
        hashes.put(key,p.sha256());
        return p;
    }

    Path file(String key) throws IOException { return track(key,Path.of(required(key))).path(); }

    void verify() throws IOException {
        if (emptyPaf!=null && (!Files.isRegularFile(emptyPaf) || Files.size(emptyPaf)!=0))
            throw new IOException("PAF changed during analysis");
        for (var pin:inputs) {
            pin.check();
            if (!pin.sha256().equals(FollowupSupport.hash(pin.path()))) throw new IOException("Input or runtime changed");
        }
    }

    private Path runtime(boolean assembly) throws IOException {
        if (!options.containsKey("runtime") || !System.getProperty("os.name","").equals("Linux"))
            throw new VariantScoreAnalysis.Unavailable("Supply --runtime from prepare.py on Linux");
        Path home=Path.of(required("runtime")).toAbsolutePath().normalize();
        var receipt=track("runtime",home.resolve("runtime.tsv"));
        var lines=Files.readAllLines(receipt.path());
        String header=assembly ?
                "mashmap\t3.1.1\t6323f31d653160fac85c77443584bc1d9c5b1d812281b63de07a2459b952fca5" :
                "bwa-meme\t1.0.4\te546cf3a5adf983cfdb7478d5a1ee1f3c7d40a68e27c55f45a7900e858763d32";
        var names=new HashSet<String>();
        if (assembly) names.add("mashmap");
        else {
            names.addAll(List.of("bwa-meme","bwa-meme_mode1","bwa-meme_mode2","build_rmis_dna.sh","bwa-meme-train-prmi"));
            for (int i=1;i<=3;i++) for (String isa:List.of("sse41","sse42","avx","avx2","avx512bw"))
                names.add("bwa-meme_mode"+i+"."+isa);
        }
        if (lines.size()!=names.size()+1 || !lines.get(0).equals(header))
            throw new IOException("Mismatched runtime receipt. Use "+header.split("\t")[0]+" from prepare.py");
        for (String row:lines.subList(1,lines.size())) {
            String[] f=row.split("\t",-1);
            if (f.length!=2 || !f[0].startsWith("bin/") || !names.remove(f[0].substring(4)))
                throw new IOException("Unexpected executable in runtime receipt");
            Path exe=home.resolve(f[0]);
            if (!Files.isExecutable(exe)) throw new VariantScoreAnalysis.Unavailable("Restore executable "+f[0]);
            if (!exe.toRealPath().startsWith(home.toRealPath()) || !track(f[0],exe).sha256().equals(f[1]))
                throw new IOException("Runtime verification failed for "+f[0]);
        }
        manifest.put("release",assembly ? "MashMap 3.1.1" : "BWA-MEME 1.0.4 mode 1");
        return home.resolve("bin");
    }

    private String threads() {
        return Integer.toString(FollowupSupport.integer(options,"threads",2,1,256));
    }

    private void call(Path cwd,String name,Path executable,String... args) throws IOException,InterruptedException {
        List<String> cmd=new ArrayList<>();
        cmd.add(executable.toString());
        cmd.addAll(List.of(args));
        commands.add(cmd);
        CropSvCli.execute(cmd,cwd,root.resolve(name+".log"),timeout,false);
    }

    boolean map(boolean run) throws IOException,InterruptedException {
        Path bin=run ? runtime(true) : null;
        var qs=MummerFasta.stage(file("queries"),dir.resolve("queries.fa"));
        var ts=MummerFasta.stage(file("targets"),dir.resolve("targets.fa"));
        if (run && (qs.values().stream().anyMatch(n->n>Integer.MAX_VALUE) ||
                ts.values().stream().anyMatch(n->n>Integer.MAX_VALUE)))
            throw new IOException("The default 3.1.1 build needs individual contigs within 32-bit coordinates");
        Path paf;
        if (run) {
            call(dir,"mashmap",bin.resolve("mashmap"),"-r","targets.fa","-q","queries.fa",
                    "--pi","95","-f","one-to-one","-t",threads(),"-o","out/map.paf");
            paf=output.resolve("map.paf");
            if (!Files.isRegularFile(paf)) throw new IOException("Missing map.paf. Inspect mashmap.log");
        } else {
            paf=Path.of(required("paf")).toAbsolutePath().normalize();
            if (!Files.isRegularFile(paf)) throw new VariantScoreAnalysis.Unavailable("Restore --paf");
            if (Files.size(paf)==0) {
                emptyPaf=paf;
                hashes.put("paf",FollowupSupport.hash(paf));
            } else paf=file("paf");
        }
        long n=MashMapSummary.summarize(paf,qs,ts,output);
        manifest.put("queries",qs.size());
        manifest.put("targets",ts.size());
        manifest.put("mapped_queries",n);
        warnings.add("P164 cumulative length uses the reported PAF block field. The exact field was unspecified. "
                +"Check span and union alternatives, duplicates and ties. Retain subthreshold estimates accepted by MashMap. "
                +"Mappings alone do not include Hi-C support.");
        return n>0;
    }

    private Path emptyPaf;

    boolean filter(Path sam) throws IOException {
        Path mask=options.containsKey("mask") ? file("mask") : null;
        if (mask==null) warnings.add("No --mask supplied. The P113 rRNA/tRNA exclusion was skipped. "
                +"Supply the correct assembly-specific BED to include it.");
        long n=EuSeqAlignments.filter(sam,mask,output);
        manifest.put("retained_records",n);
        warnings.add("P113 keeps alignments with MAPQ >= 10. BED exclusions use unstranded reference spans. "
                +"Gene-body counting and differential analysis remain separate.");
        return n>0;
    }

    boolean index() throws IOException,InterruptedException {
        Path bin=runtime(false);
        var contigs=MummerFasta.stage(file("reference"),dir.resolve(BwaMemeIndex.REF));
        manifest.put("reference_contigs",contigs.size());
        call(dir,"index",bin.resolve("bwa-meme_mode1"),"index","-a","meme",BwaMemeIndex.REF,"-t",threads());
        Path sa=dir.resolve(BwaMemeIndex.SA);
        if (!Files.isRegularFile(sa) || Files.size(sa)<=8)
            throw new IOException("Missing learned suffix array. Check index.log and available disk and memory");
        call(dir,"train",bin.resolve("bwa-meme-train-prmi"),"--threads",threads(),"--data-path",".",
                BwaMemeIndex.SA,BwaMemeIndex.SA,"pwl,linear,linear_spline","268435456");
        BwaMemeIndex.save(dir,output,hashes.get("runtime"));
        warnings.add("Keep the index and runtime receipts together. Use align to check the trained index on reads.");
        return true;
    }

    // Version 1.0.4 uses strnlen_s(seq, ERT_MAX_READ_LEN) on both mates in bwa.cpp.
    static Map<String,Object> inspectReads(Path first,Path second) throws IOException {
        var limits=new BwaMem2Fastq.Limits(Long.MAX_VALUE,Long.MAX_VALUE,1<<22,301,Long.MAX_VALUE,Long.MAX_VALUE);
        try {
            return BwaMem2Fastq.inspect(first,second,limits,()->{});
        } catch (IOException e) {
            throw new IOException("Check FASTQ and mate order. BWA-MEME 1.0.4 requires reads of at most "
                    +"301 bases to avoid truncation. For longer reads choose another aligner. "+e.getMessage(),e);
        }
    }

    boolean align() throws IOException,InterruptedException {
        Path bin=runtime(false);
        Path prefix=BwaMemeIndex.load(Path.of(required("index")),this,hashes.get("runtime"));
        Path first=file("reads").toRealPath();
        Path second=options.containsKey("reads2") ? file("reads2").toRealPath() : null;
        if (second!=null && Files.isSameFile(first,second))
            throw new IOException("Supply two distinct mate files");
        var facts=inspectReads(first,second);
        manifest.put("fastq",facts);
        var args=new ArrayList<>(List.of("mem","-7","-Y","-t",threads(),"-o","out/aligned.sam",
                prefix.toString(),first.toString()));
        if (second!=null) args.add(second.toString());
        call(dir,"align",bin.resolve("bwa-meme_mode1"),args.toArray(String[]::new));
        try (var lines=Files.lines(root.resolve("align.log"))) {
            if (lines.noneMatch(s->s.contains("Loading RMI model and Pac reference file took")))
                throw new IOException("Learned seeding not confirmed. Inspect align.log for model loading");
        }
        Path sam=output.resolve("aligned.sam");
        if (!Files.isRegularFile(sam) || Files.size(sam)==0)
            throw new IOException("Missing SAM. Inspect align.log");
        boolean kept=filter(sam);
        var totals=Files.readAllLines(output.resolve("counts.tsv")).get(1).split("\t");
        long primary=Long.parseLong(totals[0])-Long.parseLong(totals[1])-Long.parseLong(totals[2]);
        if (primary!=((Number)facts.get("original_reads")).longValue())
            throw new IOException("Primary SAM count differs from the number of reads. Check align.log");
        warnings.add("Mode 1 and learned seeding are explicit. P113 reports supplementary soft clipping, "
                +"but does not identify the memory mode or exact reference build. Check adapter trimming separately.");
        return kept;
    }
}
