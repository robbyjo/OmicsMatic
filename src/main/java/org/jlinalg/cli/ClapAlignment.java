/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.regex.Pattern;
import java.util.concurrent.TimeUnit;

/** P027 paired-end adaptation. Preserve the CLAP mate selection before the modified STAR step. */
final class ClapAlignment {
    private final Path scratch, dest, runtime, star, repeat;
    private final String threads;
    private final Map<String,String> versions=new LinkedHashMap<>();
    private final List<List<String>> commands=new ArrayList<>();

    private ClapAlignment(Map<String,String> opts,Path dest) throws IOException {
        this.dest=dest;
        scratch=Files.createDirectory(dest.resolve("scratch")).toAbsolutePath();
        runtime=directory(opts,"runtime");
        star=directory(opts,"star-index");
        repeat=Path.of(opts.get("repeat-index")).toAbsolutePath().normalize();
        threads=opts.getOrDefault("threads","1");
        if (!threads.matches("[1-9][0-9]?")) throw new IOException("Choose 1 through 99 threads");
        if (!System.getProperty("os.name").equals("Linux"))
            throw new NoSuchFileException("Use a Linux runtime for the P027 alignment profile");
        if (!runtime.toString().matches("[a-zA-Z0-9_./+-]+"))
            throw new IOException("Use a simple installation path without spaces for upstream wrappers");
    }

    private static Path directory(Map<String,String> opts,String key) throws IOException {
        Path p=Path.of(opts.get(key)).toAbsolutePath().normalize();
        if (!Files.isDirectory(p)) throw new NoSuchFileException("Supply --"+key);
        return p;
    }

    private static String id(String line,int mate,long row) throws IOException {
        if (line==null || !line.startsWith("@")) throw new IOException("Expected FASTQ header at pair "+row);
        String[] fields=line.split("\\s+",2);
        String label=fields[0].substring(1);
        if (fields.length==2 && (fields[1].startsWith("1:") || fields[1].startsWith("2:"))
                && !fields[1].startsWith(mate+":"))
            throw new IOException("Wrong CASAVA mate at pair "+row);
        if (fields.length==2 && fields[1].indexOf(' ')<0 && fields[1].indexOf(':')>=0
                && (fields[1].endsWith("/1") || fields[1].endsWith("/2")) && !fields[1].endsWith("/"+mate))
            throw new IOException("Wrong secondary mate at pair "+row);
        if (label.endsWith("/1") || label.endsWith("/2")) {
            if (!label.endsWith("/"+mate)) throw new IOException("Wrong mate identifier at pair "+row);
            label=label.substring(0,label.length()-2);
        }
        if (label.isEmpty()) throw new IOException("Empty identifier at pair "+row);
        return label;
    }

    private static void fastqBody(BufferedReader in,long n) throws IOException {
        String bases=in.readLine(),plus=in.readLine(),scores=in.readLine();
        if (bases==null || bases.isEmpty() || plus==null || !plus.startsWith("+")
                || scores==null || bases.length()!=scores.length())
            throw new IOException("Malformed FASTQ record at pair "+n);
    }

    static long pairs(Path one,Path two) throws IOException {
        if (Files.isSameFile(one,two)) throw new IOException("Specify distinct mates");
        try (var a=FollowupSupport.textReader(one);var b=FollowupSupport.textReader(two)) {
            long n=0;
            for (;;) {
                String left=a.readLine(),right=b.readLine();
                if (left==null && right==null) return n;
                n++;
                if (!id(left,1,n).equals(id(right,2,n))) throw new IOException("Different identifiers at pair "+n);
                fastqBody(a,n);
                fastqBody(b,n);
            }
        }
    }

    private void dependencies(Map<String,Path> files) throws IOException {
        for (String name:List.of("STAR","bowtie2","bowtie2-align-s","bowtie2-align-l","fastqc","trim_galore","cutadapt")) {
            var path=runtime.resolve("bin").resolve(name);
            if (!Files.isRegularFile(path) || !Files.isExecutable(path))
                throw new NoSuchFileException("Install "+name+" under runtime/bin");
            files.put("runtime/"+name,path);
        }
        files.put("runtime/picard",runtime.resolve("picard.jar"));
        for (String name:List.of("Genome","SA","SAindex","genomeParameters.txt","chrName.txt","chrLength.txt",
                "chrNameLength.txt","chrStart.txt"))
            files.put("star/"+name,star.resolve(name));
        try (var listed=Files.list(star)) {
            for (var f:listed.filter(Files::isRegularFile).toList()) files.put("star/"+f.getFileName(),f);
        }
        String suffix=Files.exists(Path.of(repeat+".1.bt2l"))?".bt2l":".bt2";
        for (String name:List.of("1","2","3","4","rev.1","rev.2"))
            files.put("bowtie2/"+name,Path.of(repeat+"."+name+suffix));
        for (var e:files.entrySet()) {
            if (!Files.isRegularFile(e.getValue()) || !Files.isReadable(e.getValue()))
                throw new NoSuchFileException("Missing "+e.getKey()+". Supply complete indexes and matching software");
        }
    }

    private void execute(String step,String expected,String... args) throws IOException,InterruptedException {
        var command=new ArrayList<>(Arrays.asList(args));
        if (Set.of("bowtie2","STAR","fastqc","trim_galore","cutadapt").contains(command.get(0)))
            command.set(0,runtime.resolve("bin").resolve(command.get(0)).toString());
        commands.add(command);
        var log=dest.resolve(step+".log");
        ProcessBuilder builder=new ProcessBuilder(command).directory(scratch.toFile())
                .redirectErrorStream(true).redirectOutput(log.toFile());
        var env=builder.environment();
        env.put("PATH",runtime.resolve("bin")+File.pathSeparator+env.getOrDefault("PATH",""));
        env.put("LC_ALL","C");
        env.put("TMPDIR",scratch.toString());
        env.put("OMP_NUM_THREADS",threads);
        Process process;
        try { process=builder.start(); }
        catch (IOException ex) { throw new NoSuchFileException("Cannot start "+args[0]+". Check PATH and runtime permissions"); }
        try {
            if (!process.waitFor(expected==null?48:2,expected==null?TimeUnit.HOURS:TimeUnit.MINUTES))
                throw new IOException("Timeout during "+step);
        } finally {
            if (process.isAlive()) {
                process.descendants().forEach(ProcessHandle::destroyForcibly);
                process.destroyForcibly();
            }
        }
        if (expected!=null) {
            var version=Pattern.compile("(?<![0-9.])"+Pattern.quote(expected)+"(?![0-9.])");
            try (var lines=Files.lines(log)) {
                var match=lines.filter(s->!s.isBlank() && (expected.isEmpty() || version.matcher(s).find())).findFirst();
                if (match.isEmpty() || process.exitValue()!=0 && !step.equals("picard-version"))
                    throw new NoSuchFileException("Supply "+step+" "+expected+" and its dependencies");
                versions.put(step,match.get().strip());
            }
        } else if (process.exitValue()!=0) {
            String detail="";
            try (var lines=Files.lines(log)) {
                detail=lines.filter(s->!s.isBlank()).reduce((a,b)->b).orElse("");
            }
            throw new IOException(step+" exited "+process.exitValue()+". "+detail.substring(0,Math.min(260,detail.length())));
        }
    }

    private String picard() { return runtime.resolve("picard.jar").toString(); }
    private void probe() throws IOException,InterruptedException {
        execute("trim-version","0.6.2","trim_galore","--version");
        execute("fastqc-version","0.11.8","fastqc","--version");
        execute("cutadapt-version","4.9","cutadapt","--version");
        execute("bowtie-version","2.5.1","bowtie2","--version");
        execute("star-version","2.7.9a","STAR","--version");
        execute("picard-version","2.18.7","java","-jar",picard(),"MarkDuplicates","--version");
        execute("samtools-version","","samtools","--version-only");
        execute("zcat-version","","zcat","--version");
    }

    private Path input(Path src,String label) throws IOException {
        try (var in=Files.newInputStream(src)) {
            if (in.read()!=31 || in.read()!=139) throw new IOException("Supply gzip-compressed paired FASTQ files");
        }
        Path local=scratch.resolve(label);
        Files.copy(src,local);
        return local;
    }

    private void retain(String source,String name) throws IOException {
        var file=scratch.resolve(source);
        if (!Files.isRegularFile(file) || Files.size(file)==0) throw new IOException("No "+source+" from upstream tool");
        Files.move(file,dest.resolve(name));
    }

    private Map<String,Long> process(Map<String,Path> files,List<String> warnings)
            throws IOException,InterruptedException {
        var counts=new LinkedHashMap<String,Long>();
        counts.put("output_rows",0L);
        long reads=pairs(input(files.get("r1"),"R1.fastq.gz"),input(files.get("r2"),"R2.fastq.gz"));
        counts.put("raw_pairs",reads);
        if (reads==0) return counts;
        execute("trim",null,"trim_galore","--paired","--gzip","--cores","1","--quality","20",
                "--fastqc","-o",".","R1.fastq.gz","R2.fastq.gz");
        String first="R1_val_1.fq.gz",second="R2_val_2.fq.gz";
        long trimmed=pairs(scratch.resolve(first),scratch.resolve(second));
        if (trimmed>reads) throw new IOException("Unexpected pair count after trimming");
        counts.put("trimmed_pairs",trimmed);
        if (trimmed==0) return counts;
        for (String stem:List.of("R1_val_1","R2_val_2")) {
            for (String ext:List.of(".html",".zip")) retain(stem+"_fastqc"+ext,stem+"_fastqc"+ext);
        }
        execute("bowtie",null,"bowtie2","-p",threads,"-t","-x",repeat.toString(),"-1",first,
                "-2",second,"-S","repeats.sam");
        // The source drops singletons AFTER flag 4 filtering. A discordant or mixed pair
        // cannot be treated as two unaligned mates merely because it failed concordance.
        execute("filter",null,"samtools","view","-b","-f","4","-o","unmapped.bam","repeats.sam");
        execute("name-sort",null,"samtools","sort","-n","-o","byname.bam","unmapped.bam");
        execute("mates",null,"samtools","fastq","-1","kept1.fq.gz","-2","kept2.fq.gz",
                "-0","/dev/null","-s","/dev/null","-n","byname.bam");
        long remaining=pairs(scratch.resolve("kept1.fq.gz"),scratch.resolve("kept2.fq.gz"));
        if (remaining>trimmed) throw new IOException("More paired reads after subtraction");
        counts.put("unaligned_pairs",remaining);
        counts.put("removed_pairs",trimmed-remaining);
        if (remaining==0) return counts;
        execute("star",null,"STAR","--genomeDir",star.toString(),"--readFilesIn","kept1.fq.gz","kept2.fq.gz",
                "--runThreadN",threads,"--readFilesCommand","zcat","--alignEndsType","Local",
                "--outFilterMatchNmin","100","--outFilterScoreMin","100","--outFilterIntronMotifs",
                "RemoveNoncanonical","--outFilterMultimapNmax","1","--outFilterType","BySJout",
                "--outSAMunmapped","Within","--outReadsUnmapped","Fastx","--outFileNamePrefix","genome.");
        retain("genome.Log.final.out","star-summary.tsv");
        execute("coordinate-sort",null,"samtools","sort","-o","sorted.bam","genome.Aligned.out.sam");
        execute("duplicates",null,"java","-Xmx4g","-Djava.io.tmpdir="+scratch,"-jar",picard(),
                "MarkDuplicates","I=sorted.bam","O=unique.bam","M=metrics.txt","REMOVE_DUPLICATES=true");
        execute("quickcheck",null,"samtools","quickcheck","unique.bam");
        execute("index",null,"samtools","index","unique.bam");
        execute("counts",null,"samtools","view","-c","-F","3332","unique.bam");
        long mapped=Long.parseLong(Files.readString(dest.resolve("counts.log")).strip());
        if (mapped<0 || mapped>Math.multiplyExact(remaining,2)) throw new IOException("Invalid final mapped read count");
        counts.put("output_rows",mapped);
        retain("metrics.txt","duplicates.txt");
        retain("unique.bam","unique.bam");
        retain("unique.bam.bai","unique.bam.bai");
        if (mapped==0) warnings.add("WARNING. No primary mapped reads after duplicate removal. Inspect STAR summary.");
        return counts;
    }

    static Map<String,Long> run(Map<String,String> opts,Map<String,Path> inputs,Path dir,
                                List<String> warnings,Map<String,Object> manifest)
            throws IOException,InterruptedException {
        if (Files.isSameFile(inputs.get("r1"),inputs.get("r2")))
            throw new IOException("Specify distinct mates before staging reads");
        ClapAlignment runner=new ClapAlignment(opts,dir);
        warnings.add("WARNING. P027 reconstruction from published parameters and upstream CLAPAnalysis. "
                +"Confirm the reference, structural RNA panel and indexes. Supply matching paired FASTQ files.");
        var deps=new TreeMap<String,Path>();
        runner.dependencies(deps);
        var digests=new TreeMap<String,String>();
        for (var entry:deps.entrySet()) digests.put(entry.getKey(),FollowupSupport.hash(entry.getValue()));
        manifest.put("index_and_tool_sha256",digests);
        manifest.put("versions",runner.versions);
        manifest.put("commands",runner.commands);
        runner.probe();
        var result=runner.process(inputs,warnings);
        for (var entry:deps.entrySet()) {
            if (!digests.get(entry.getKey()).equals(FollowupSupport.hash(entry.getValue())))
                throw new IOException("Index or tool changed during processing "+entry.getKey());
        }
        FollowupSupport.removeTree(runner.scratch);
        return result;
    }
}
