/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.nio.charset.StandardCharsets;
import java.util.*;
import java.util.regex.Pattern;
import java.util.concurrent.TimeUnit;
import htsjdk.samtools.*;

/** Executes the P036 FASTQ-to-calls data flow using the study versions and the project's checked profiles. */
final class DuplexPipeRun {
    private static final String FGBIO = "bb875e9a9218b841f39bdd007492b56be25b4d112ef7c22311c554b7b60fcd2c";
    private final Map<String,String> options;
    private final Map<String,Object> manifest;
    private final List<String> warnings;
    private final Path root, work, out;
    private final int timeout;
    private final String threads;
    private final Map<String,String> hashes = new LinkedHashMap<>();
    private final Map<String,List<String>> commands = new LinkedHashMap<>();
    private final Map<String,Long> totals = new LinkedHashMap<>();
    private Path ref, bed, jar, java, samtools, bwa, sambamba, mosdepth, perl, rscript, bin;
    private VarDictCli.Settings settings;
    private Map<String,Integer> reference;
    private VarDictFiles.Targets targets;

    DuplexPipeRun(Map<String,String> options, Path root, Path work, Path out,
                  Map<String,Object> manifest, List<String> warnings) {
        this.options=options;
        this.root=root;
        this.work=work;
        this.out=out;
        this.manifest=manifest;
        this.warnings=warnings;
        timeout=FollowupSupport.integer(options,"timeout",86400,1,Integer.MAX_VALUE);
        threads=Integer.toString(FollowupSupport.integer(options,"threads",2,1,128));
        manifest.put("workflow_revision","e7bbb9e48c41ddec2a87db557f1d937bfd6d5042");
        manifest.put("source_sha256",hashes);
        manifest.put("commands",commands);
        manifest.put("counts",totals);
    }

    String required(String key) { return FollowupSupport.required(options,key); }

    private Path pin(Path file) throws IOException {
        Path p=VarDictFiles.readable(file,"input or program");
        if (!hashes.containsKey(p.toString())) hashes.put(p.toString(),FollowupSupport.hash(p));
        return p;
    }

    void verify() throws IOException {
        for (var entry:hashes.entrySet()) {
            if (!entry.getValue().equals(FollowupSupport.hash(Path.of(entry.getKey()))))
                throw new IOException("Input or dependency changed during execution. Restore "+entry.getKey());
        }
        try (BufferedWriter w=Files.newBufferedWriter(out.resolve("summary.tsv"))) {
            w.write("metric\tvalue\n");
            for (var e:totals.entrySet()) w.write(e.getKey()+"\t"+e.getValue()+"\n");
        }
    }

    private Path file(String key) throws IOException { return pin(Path.of(required(key))); }
    private Path program(String key,String fallback) throws IOException {
        return pin(VarDictRelease.program(options.getOrDefault(key,fallback)));
    }

    private static String id(String text) {
        if (!text.matches("[A-Za-z0-9][A-Za-z0-9_.-]*"))
            throw new IllegalArgumentException("Use letters, digits, underscores, hyphens or periods for sample and library IDs. Start with a letter or digit");
        return text;
    }

    private void command(String label, Path from, Path to, List<String> argv) throws IOException,InterruptedException {
        if (commands.putIfAbsent(label,argv)!=null) throw new IOException("Repeated workflow step "+label);
        Path log=root.resolve(label+".log");
        try {
            if (to==null) CropSvCli.execute(argv,work,log,timeout,false);
            else VarDictRelease.stage(argv,work,from,to,log,timeout,warnings);
        } catch (IOException e) {
            if (Files.isRegularFile(log)) {
                try (var lines=Files.lines(log,StandardCharsets.ISO_8859_1)) {
                    if (lines.anyMatch(s->s.contains("error while loading shared libraries") || s.contains("No such file or directory: 'Rscript'")))
                        throw new VarDictFiles.Missing("Restore runtime dependencies for "+label+". See "+log.getFileName());
                }
            }
            throw e;
        }
    }

    private void step(String label, Object... args) throws IOException,InterruptedException {
        command(label,null,null,Arrays.stream(args).map(Object::toString).toList());
    }

    private Path version(String key,String expected) throws IOException,InterruptedException {
        Path path=program(key,key);
        String label="version-"+key;
        Path log=root.resolve(label+".log");
        if (key.equals("bwa")) {
            // BWA 0.7.17 prints its usage and version and exits 1 with no arguments.
            commands.put(label,List.of(path.toString()));
            Process p=new ProcessBuilder(path.toString()).directory(work.toFile()).redirectErrorStream(true)
                    .redirectOutput(log.toFile()).start();
            try {
                p.getOutputStream().close();
                if (!p.waitFor(Math.min(timeout,30),TimeUnit.SECONDS))
                    throw new IOException("BWA version check timed out");
                if (p.exitValue()!=1) throw new IOException("Unexpected BWA version exit. See "+log.getFileName());
            } finally {
                if (p.isAlive()) { p.destroyForcibly(); p.waitFor(); }
            }
        } else step(label,path,"--version");
        try (var lines=Files.lines(log,StandardCharsets.ISO_8859_1)) {
            Pattern pattern=Pattern.compile(expected);
            if (lines.noneMatch(s->pattern.matcher(s.trim()).find()))
                throw new IOException("Wrong "+key+" release for P036. Inspect "+log.getFileName());
        }
        return path;
    }

    private void setup(boolean raw) throws IOException,InterruptedException {
        if (!System.getProperty("os.name").equals("Linux"))
            throw new VarDictFiles.Missing("Run the external workflow on Linux");
        ref=file("reference");
        bed=file("bed");
        reference=VarDictFiles.reference(ref,pin(Path.of(ref+".fai")));
        targets=VarDictFiles.bed(bed,false,reference);
        settings=VarDictCli.Settings.parse(Map.of("sample",id(required("sample")),"profile","p036",
                "mode","single","threads",threads));
        Path dist=Path.of(required("vardict")).toAbsolutePath().normalize();
        for (var p:VarDictRelease.check(dist).keySet()) pin(p);
        bin=dist.resolve("bin");
        java=pin(VarDictRelease.launcherJava());
        rscript=program("rscript","Rscript");
        perl=program("perl","perl");
        samtools=version("samtools","^samtools 1[.]19[.]2(?:$|[- ])");
        sambamba=version("sambamba","^sambamba 1[.]0(?:[.]0)?(?:$|[- ])");
        mosdepth=version("mosdepth","^mosdepth 0[.]3[.]5(?:$|[- ])");
        if (raw) {
            id(required("library"));
            bwa=version("bwa","^Version: 0[.]7[.]17(?:$|[- ])");
            jar=file("fgbio");
            if (!FGBIO.equals(hashes.get(jar.toString()))) throw new IOException("Restore the official fgbio 2.2.1 JAR");
            for (String suffix:List.of(".amb",".ann",".bwt",".pac",".sa")) pin(Path.of(ref+suffix));
            Path dict=ref.resolveSibling(ref.getFileName().toString().replaceFirst("(?i)[.](fa|fna|fasta)$","")+".dict");
            pin(dict);
        }
        warnings.add("P036 software workflow through stringent VarDict calls. Use a matching genome, targets and read layout. "
                +"VEP annotation, downstream somatic selection and interpretation are separate. Keep BAMs, VCFs and logs private.");
    }

    static String structure(String s) {
        if (!s.matches("[1-9][0-9]*M(?:[1-9][0-9]*S)?(?:[1-9][0-9]*|[+])T"))
            throw new IllegalArgumentException("Use a molecular tag, optional spacer and template, e.g. 8M1S142T or 10M1S+T");
        return s;
    }

    private Path fg(String label,String op,Map<String,String> config) throws IOException,InterruptedException {
        Path folder=Files.createDirectory(work.resolve(label));
        var args=new ArrayList<>(List.of(java.toString(),"-XX:ActiveProcessorCount="+threads,"-Xmx8g","-jar",jar.toString()));
        args.addAll(FgbioCli.arguments(op,true,config,folder,folder));
        command(label,null,null,args);
        if (op.equals("duplex-metrics")) {
            try (var files=Files.list(folder)) {
                for (var path:files.toList()) {
                    if (path.getFileName().toString().startsWith("metrics."))
                        Files.move(path,out.resolve(path.getFileName()));
                }
            }
            for (var suffix:List.of("duplex_family_sizes.txt","duplex_umi_counts.txt","family_sizes.txt",
                    "duplex_yield_metrics.txt","umi_counts.txt","duplex_qc.pdf")) {
                if (Files.size(out.resolve("metrics."+suffix))==0)
                    throw new IOException("Empty fgbio metrics output. Inspect "+label+".log");
            }
            return folder;
        }
        if (op.equals("group")) Files.move(folder.resolve("family-size-histogram.txt"),out.resolve("family-size-histogram.txt"));
        Path bam=folder.resolve("output.bam");
        if (!Files.isRegularFile(bam) || Files.size(bam)==0)
            throw new IOException("Missing BAM. Inspect "+label+".log");
        return bam;
    }

    private Path map(String name,Path unmapped) throws IOException,InterruptedException {
        Path fastq=work.resolve(name+".interleaved.fq"), sam=work.resolve(name+".sam");
        command(name+"-fastq",null,fastq,List.of(samtools.toString(),"fastq",unmapped.toString()));
        if (Files.size(fastq)==0) throw new IOException("No FASTQ records to align at "+name);
        command(name+"-bwa",null,sam,List.of(bwa.toString(),"mem","-p","-t",threads,"-K","150000000",
                "-Y",ref.toString(),fastq.toString()));
        Files.delete(fastq);
        Path zipped=fg(name+"-zip","zipper",Map.of("input",sam.toString(),"reference",ref.toString(),
                "unmapped",unmapped.toString(),"zip-stage",name));
        Files.delete(sam);
        return zipped;
    }

    private Path sort(String mode,Path input,String label) throws IOException,InterruptedException {
        Path sorted=work.resolve(label+".bam");
        step(label,samtools,"sort",mode,"-@",threads,"-o",sorted,input);
        return sorted;
    }

    private static boolean hasRecords(Path bam) throws IOException {
        try (var reader=SamReaderFactory.makeDefault().validationStringency(ValidationStringency.SILENT).open(bam);
             var records=reader.iterator()) {
            return records.hasNext();
        }
    }

    private Path fastq() throws IOException,InterruptedException {
        Path a=file("read1"),b=file("read2");
        if (Files.isSameFile(a,b)) throw new IllegalArgumentException("Supply distinct mate FASTQs");
        String rs=structure(options.getOrDefault("structure","8M1S142T"));
        manifest.put("read_structure",rs);
        if (!rs.equals("8M1S142T")) warnings.add("Read structure "+rs+" differs from the published 8M1S142T profile.");
        Path raw=fg("reads","fastq-to-bam",Map.of("read1",a.toString(),"read2",b.toString(),
                "sample",settings.sample(),"library",required("library"),"read-structure1",rs,"read-structure2",rs));
        Path joined=map("raw",raw);
        Files.delete(raw);
        Path sorted=sort("--template-coordinate",joined,"template");
        Files.delete(joined);
        Path grouped=fg("group","group",Map.of("input",sorted.toString()));
        Files.delete(sorted);
        if (!hasRecords(grouped)) return null;
        fg("metrics","duplex-metrics",Map.of("input",grouped.toString()));
        Path called=fg("call","call-duplex",Map.of("input",grouped.toString(),"threads",threads));
        Files.delete(grouped);
        if (!hasRecords(called)) return null;
        Path remapped=map("consensus",called);
        Files.delete(called);
        Path filtered=fg("consensus-filter","filter-consensus",Map.of("input",remapped.toString(),"reference",ref.toString()));
        Files.delete(remapped);
        if (!hasRecords(filtered)) return null;
        Path names=sort("-n",filtered,"names");
        Files.delete(filtered);
        return fg("clip","clip",Map.of("input",names.toString(),"reference",ref.toString()));
    }

    private long pairs(Path bam,Path dest) throws IOException {
        Map<String,Long> counts=DuplexPipePairs.filter(bam,dest);
        totals.putAll(counts);
        return counts.get("kept_pairs");
    }

    private long pileup(Path source) throws IOException {
        Map<String,Long> counts=DuplexPipeCounts.count(source,out.resolve("counts.tsv.gz"));
        counts.forEach((k,v)->totals.put("pileup_"+k,v));
        warnings.add("P036 counts literal characters, including indel payload letters. ALT contains the input depth. "
                +"DEPTH counts A/C/G/T plus reference symbols. Check pileup_depth_mismatch_rows before using these counts.");
        return counts.get("rows");
    }

    private long variants(Path bam) throws IOException,InterruptedException {
        Path raw=work.resolve("caller.tsv"), tested=work.resolve("tested.tsv"), vcf=out.resolve("variants.vcf");
        command("caller",null,raw,settings.caller(bin,bam,null,ref,bed));
        command("strand",raw,tested,settings.statistics(rscript.toString(),bin));
        long records=VarDictCli.inspectTable(raw).rows();
        if (records!=VarDictCli.inspectTable(tested).rows()) throw new IOException("Strand test row count mismatch");
        command("converter",tested,vcf,settings.converter(perl.toString(),bin));
        totals.put("caller_rows",records);
        long n=VarDictFiles.validateVcf(vcf,List.of(settings.sample()),reference);
        totals.put("variant_records",n);
        warnings.add("The verified VarDictJava 1.8.3 distribution can label VCF headers 1.8.2. Consult the runtime hashes.");
        return n;
    }

    boolean run(String mode) throws IOException,InterruptedException {
        if (mode.equals("counts")) return pileup(file("pileup"))>0;
        if (mode.equals("pairs")) {
            warnings.add("pairs.bam preserves the input header and emits R1 then R2 in completion order. "
                    +"Coordinate-sort and index again before any interval query.");
            return pairs(file("bam"),out.resolve("pairs.bam"))>0;
        }
        boolean raw=mode.equals("run");
        setup(raw);
        Path source=raw ? fastq() : file("bam");
        if (source==null) {
            warnings.add("No molecular families or consensus reads survived. Check the layout and stage logs. Calling skipped.");
            return false;
        }
        Path clipped=out.resolve("clipped.bam");
        if (raw) Files.move(source,clipped);
        else {
            warnings.add("Resumed from the supplied clipped BAM. Upstream grouping and clipping are unverified.");
            Files.copy(source,clipped);
        }
        step("index-clipped",samtools,"index",clipped);
        VarDictFiles.Alignment.from(clipped).validate(reference,targets.contigs());
        Path pairFile=work.resolve("pairs.bam");
        if (pairs(clipped,pairFile)==0) {
            warnings.add("No pairs passed AS minus XS > 50 on both mates. Downstream steps skipped.");
            return false;
        }
        Path filtered=out.resolve("filtered.bam");
        step("coordinate",sambamba,"sort","-t",threads,"-o",filtered,pairFile);
        step("index-filtered",samtools,"index",filtered);
        VarDictFiles.Alignment.from(filtered).validate(reference,targets.contigs());
        step("depth",mosdepth,"--threads","1","--by",bed,out.resolve("coverage"),filtered);
        if (!Files.isRegularFile(out.resolve("coverage.regions.bed.gz")))
            throw new IOException("Missing mosdepth regions. Inspect depth.log");
        Path pile=work.resolve("mpileup.txt");
        command("mpileup",null,pile,List.of(samtools.toString(),"mpileup","--fasta-ref",ref.toString(),
                "--no-BAQ","--max-depth","0","--min-BQ","2","--no-output-ends","--positions",bed.toString(),filtered.toString()));
        pileup(pile);
        return variants(filtered)>0;
    }
}
