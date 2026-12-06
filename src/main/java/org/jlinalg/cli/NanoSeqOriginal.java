/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.SamReaderFactory;
import htsjdk.samtools.ValidationStringency;
import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;
import java.util.regex.Pattern;

/** Runs the external NanoSeq programs on private basenames, checking each stage before admitting its products. */
final class NanoSeqOriginal {
    static final class Missing extends IOException {
        private static final long serialVersionUID = 1L;
        Missing(String message) { super(message); }
    }

    private final Map<String,String> opts;
    private final Path stage,work,products,runtime;
    private final Map<String,String> inputs = new LinkedHashMap<>();
    private final Map<String,String> binaries = new LinkedHashMap<>();
    private final List<List<String>> commands = new ArrayList<>();
    private final List<String> notes = new ArrayList<>();
    private final Map<String,Object> result = new LinkedHashMap<>();
    private final int timeout;
    private static final Pattern NUMBER = Pattern.compile("[+-]?(?:[0-9]+(?:\\.[0-9]*)?|\\.[0-9]+)(?:[eE][+-]?[0-9]+)?");
    private static final Pattern CONTIG = Pattern.compile("[a-zA-Z0-9_][a-zA-Z0-9_.-]*");

    NanoSeqOriginal(Map<String,String> opts,Path stage,Path work,Path products,Map<String,Object> manifest) {
        this.opts=opts; this.stage=stage; this.work=work; this.products=products;
        String dir=opts.getOrDefault("runtime-dir",System.getenv("NANOSEQ_BIN"));
        runtime=dir==null ? null : Path.of(dir).toAbsolutePath().normalize();
        timeout=FollowupSupport.integer(opts,"timeout-seconds",0,0,Integer.MAX_VALUE);
        manifest.put("upstream_qualified_release","3.5.5");
        manifest.put("upstream_commands",commands);
        manifest.put("upstream_binary_sha256",binaries);
        manifest.put("scientific_input_sha256",inputs);
    }

    Map<String,Object> run(String op) throws Exception {
        switch (op) {
            case "tag-bundles-original","sample-bundles-original" -> bundles(op.equals("sample-bundles-original"));
            case "site-table-original" -> siteTable();
            case "call-substitutions-original" -> substitutions();
            case "call-indels-original" -> indels();
            case "run-original" -> workflow();
            default -> throw new IllegalArgumentException("Unknown original command " + op);
        }
        for (var e : inputs.entrySet()) if (!e.getValue().equals(FollowupSupport.hash(Path.of(e.getKey()))))
            throw new IOException("Scientific input changed: " + e.getKey());
        result.put("warnings",notes);
        return result;
    }

    private void track(Path p) throws IOException {
        if (!inputs.containsKey(p.toString())) inputs.put(p.toString(),FollowupSupport.hash(p));
    }

    private void link(Path source,String name) throws IOException {
        if (!Files.isRegularFile(source)) throw new NoSuchFileException(source.toString());
        track(source);
        Path target=work.resolve(name), original=source.toRealPath();
        try { Files.createLink(target,original); }
        catch (UnsupportedOperationException | IOException noHardLink) {
            try { Files.createSymbolicLink(target,original); }
            catch (UnsupportedOperationException | IOException noSymlink) { Files.copy(original,target); }
        }
    }

    private String alignment(String key,boolean indexed) throws IOException {
        Path p=NanoSeqCli.input(opts,key);
        String filename=p.getFileName().toString().toLowerCase(Locale.ROOT);
        boolean cram=filename.endsWith(".cram");
        if (!cram && !filename.endsWith(".bam")) throw new IOException("--" + key + " must be a BAM or CRAM file");
        String name=key + (cram ? ".cram" : ".bam");
        link(p,name);
        if (indexed) {
            String suffix=cram ? ".crai" : ".bai";
            Path idx=Path.of(p+suffix);
            if (!Files.isRegularFile(idx)) {
                Path alt=p.resolveSibling(p.getFileName().toString().replaceFirst("(?i)\\.(bam|cram)$",suffix));
                if (Files.isRegularFile(alt)) idx=alt;
                else if (!cram && Files.isRegularFile(Path.of(p+".csi"))) { idx=Path.of(p+".csi"); suffix=".csi"; }
            }
            link(idx,name+suffix);
            if (!cram && suffix.equals(".csi") && key.equals("duplex") && opts.containsKey("sites"))
                throw new Missing("The original indel Perl stage requires a .bam.bai index for --duplex; create it with samtools index -b");
        }
        return name;
    }

    private String reference() throws IOException {
        Path p=NanoSeqCli.input(opts,"reference");
        boolean compressed=p.toString().endsWith(".gz");
        String name=compressed ? "reference.fa.gz" : "reference.fa";
        link(p,name); link(Path.of(p+".fai"),name+".fai");
        if (compressed) link(Path.of(p+".gzi"),name+".gzi");
        return name;
    }

    private String program(String name,boolean upstream) throws IOException {
        var paths=new ArrayList<Path>();
        if (runtime != null) paths.add(runtime);
        if (!upstream || runtime == null) {
            for (String d : System.getenv().getOrDefault("PATH","").split(Pattern.quote(File.pathSeparator)))
                if (!d.isBlank()) paths.add(Path.of(d));
        }
        for (Path dir : paths) for (String suffix : File.separatorChar == '\\' ? List.of("",".exe") : List.of("")) {
            Path file=dir.resolve(name + suffix).toAbsolutePath().normalize();
            if (Files.isRegularFile(file) && Files.isExecutable(file)) {
                binaries.putIfAbsent(name,FollowupSupport.hash(file)); return file.toString();
            }
        }
        throw new Missing("Cannot find executable " + name + ". Install NanoSeq 3.5.5 and its dependencies, set --runtime-dir to the installed bin directory, and place required utilities on PATH");
    }

    private void invoke(String name,List<String> args) throws Exception {
        invoke(name,name,args);
    }

    private void invoke(String name,String label,List<String> args) throws Exception {
        var cmd=new ArrayList<>(List.of(program(name,true)));
        cmd.addAll(args); commands.add(List.copyOf(cmd));
        var pb=new ProcessBuilder(cmd).directory(work.toFile())
                .redirectOutput(stage.resolve(label+".stdout").toFile()).redirectError(stage.resolve(label+".stderr").toFile());
        if (runtime != null) pb.environment().put("PATH",runtime+File.pathSeparator+pb.environment().getOrDefault("PATH",""));
        Process child;
        try { child=pb.start(); }
        catch (IOException e) { throw new Missing("Unable to start " + name + ". Check its interpreter, dependencies and execute permissions. " + e.getMessage()); }
        try {
            child.getOutputStream().close();
            if (timeout>0 && !child.waitFor(timeout,TimeUnit.SECONDS)) throw new IOException(name+" exceeded --timeout-seconds");
            int code=child.waitFor();
            Path log=stage.resolve(label+".stderr");
            if (code!=0) {
                String tail;
                try (var f=new RandomAccessFile(log.toFile(),"r")) {
                    byte[] data=new byte[(int)Math.min(4096,f.length())];
                    f.seek(f.length()-data.length); f.readFully(data); tail=new String(data,StandardCharsets.UTF_8).strip();
                }
                if (tail.contains("Can't locate ") || tail.contains("there is no package called") ||
                        tail.contains("not found in path") || tail.contains("loading shared libraries") ||
                        tail.contains("bad interpreter") || tail.contains("No such file or directory") && code==127)
                    throw new Missing(name+" is missing a runtime dependency. "+tail);
                throw new IOException(name+" exited "+code+". See "+label+".stderr. "+tail);
            }
            try (var rows=Files.lines(log)) {
                if (rows.anyMatch(s -> s.toLowerCase(Locale.ROOT).contains("warn")))
                    notes.add(name+" reported a warning. Inspect "+label+".stderr before interpreting calls.");
            }
        } finally {
            if (child.isAlive()) {
                OwnedProcesses.descendants(child).forEach(ProcessHandle::destroyForcibly);
                child.destroyForcibly().onExit().join();
            }
        }
    }

    private Map<String,String> parameters(Set<String> integer,Set<String> decimal) throws IOException {
        var values=new LinkedHashMap<String,String>();
        if (!opts.containsKey("parameters")) return values;
        Path p=NanoSeqCli.input(opts,"parameters"); track(p);
        int n=0;
        for (String line : Files.readAllLines(p)) {
            n++;
            if (line.isBlank() || line.startsWith("#")) continue;
            String[] f=line.split("\t",-1);
            if (f.length!=2 || !(integer.contains(f[0]) || decimal.contains(f[0])))
                throw new IOException("Invalid numeric option at --parameters line "+n);
            if (integer.contains(f[0])) Integer.parseInt(f[1]);
            else if (!NUMBER.matcher(f[1]).matches() || !Double.isFinite(Double.parseDouble(f[1])))
                throw new IOException("Invalid decimal at --parameters line "+n);
            if (values.putIfAbsent(f[0],f[1])!=null) throw new IOException("Duplicate parameter "+f[0]);
        }
        return values;
    }

    private Path expected(String name) throws IOException {
        Path file=work.resolve(name);
        if (!Files.isRegularFile(file) || Files.size(file)==0) throw new IOException("Expected nonempty output "+name+" is missing");
        return file;
    }

    private void promote(String name) throws IOException {
        Files.move(expected(name),products.resolve(name));
    }

    private void bundles(boolean sample) throws Exception {
        var args=new ArrayList<>(List.of("-I",alignment("bam",false),"-O","bundles.bam"));
        if (opts.containsKey("min-reads"))
            args.addAll(List.of("-m",""+FollowupSupport.integer(opts,"min-reads",1,1,Integer.MAX_VALUE)));
        invoke(sample ? "randomreadinbundle" : "bamaddreadbundles",args);
        long n=0;
        try (var r=SamReaderFactory.makeDefault().validationStringency(ValidationStringency.SILENT).open(expected("bundles.bam"));
             var records=r.iterator()) {
            while (records.hasNext()) { records.next(); n++; }
        }
        result.put("alignment_records",n);
        if (n==0) notes.add("No reads survived bundle processing. Check preprocessing, pairing and bundle tags.");
        promote("bundles.bam");
    }

    private void siteTable() throws Exception {
        String region=FollowupSupport.required(opts,"region");
        if (!CONTIG.matcher(region).matches()) throw new IOException("Unsupported contig name "+region);
        int begin=Integer.parseInt(FollowupSupport.required(opts,"begin"));
        int end=Integer.parseInt(FollowupSupport.required(opts,"end"));
        if (begin<0 || end<begin || end==Integer.MAX_VALUE) throw new IOException("Require 0 <= begin <= end < 2147483647");
        String ref=reference();
        long length;
        try (var index=Files.lines(work.resolve(ref+".fai"))) {
            length=index.map(l->l.split("\t",3)).filter(f->f.length>=2 && f[0].equals(region))
                    .mapToLong(f->Long.parseLong(f[1])).findFirst().orElse(0);
            if (end>=length) throw new IOException("Region exceeds contig or contig absent in FASTA index: "+region+" "+begin+".."+end);
        }
        String normal=alignment("normal",true),duplex=alignment("duplex",true);
        int expectedIndex=-1;
        var reader=SamReaderFactory.makeDefault().referenceSequence(work.resolve(ref)).validationStringency(ValidationStringency.SILENT);
        for (String name : List.of(normal,duplex)) {
            try (var in=reader.open(work.resolve(name))) {
                var seq=in.getFileHeader().getSequence(region);
                if (seq==null || seq.getSequenceLength()!=length)
                    throw new IOException("Selected contig "+region+" is absent or differs in length between "+name+" and the FASTA index");
                if (expectedIndex!=-1 && seq.getSequenceIndex()!=expectedIndex)
                    throw new IOException("Selected contig "+region+" has different ordinals in the matched-normal and duplex sequence dictionaries");
                expectedIndex=seq.getSequenceIndex();
            }
        }
        var args=new ArrayList<>(List.of("-A",normal,"-B",duplex,"-R",ref,
                "-r",region,"-b",""+begin,"-e",""+end,"-O","sites.bed"));
        var params=parameters(Set.of("-Q","-M","-d"),Set.of());
        for (var e : Map.of("base-quality","-Q","mapq","-M").entrySet()) if (opts.containsKey(e.getKey())) {
            int n=FollowupSupport.integer(opts,e.getKey(),0,0,Integer.MAX_VALUE);
            if (params.putIfAbsent(e.getValue(),Integer.toString(n))!=null) throw new IOException("Duplicate option "+e.getValue());
        }
        params.forEach((k,v)->args.addAll(List.of(k,v)));
        for (var e : Map.of("snp-mask","-C","noise-mask","-D").entrySet()) {
            if (!opts.containsKey(e.getKey())) {
                notes.add("No "+e.getKey()+" supplied. Review unmasked positions before interpreting substitutions or indels.");
                continue;
            }
            Path p=NanoSeqCli.input(opts,e.getKey());
            String alias=e.getKey()+".bed.gz";
            link(p,alias); link(Path.of(p+".tbi"),alias+".tbi"); args.addAll(List.of(e.getValue(),alias));
        }
        if (FollowupSupport.bool(opts,"skip-bam-checks",false)) {
            args.add("-t"); notes.add("The original DSA header checks were disabled. OmicsMatic verified the selected contig length and ordinal in both libraries. Verify read-bundle preprocessing.");
        }
        invoke("dsa",args);
        long n=sites(expected("sites.bed.gz"),false);
        if (n==0) notes.add("No duplex sites passed in this interval. Check coordinates, coverage and preprocessing.");
        result.put("site_rows",n); promote("sites.bed.gz");
    }

    private static long sites(Path file,boolean indel) throws IOException {
        long n=0;
        try (var lines=FollowupSupport.textReader(file)) {
            String line;
            while ((line=lines.readLine())!=null) {
                if (line.startsWith("#") || line.isBlank()) continue;
                String[] f=line.split("\t",-1);
                if (f.length!=45) throw new IOException("Expected 45 NanoSeq DSA columns at data row "+(n+1));
                // The original indel Perl program sends the bundle's contig and integer coordinates to samtools.
                if (indel && (!CONTIG.matcher(f[0]).matches() || !f[20].matches("[A-Za-z0-9_]+\\|[A-Za-z0-9_]+") ||
                        Integer.parseInt(f[18])<0 || Integer.parseInt(f[19])<0))
                    throw new IOException("Invalid indel read-bundle identifier at data row "+(n+1));
                n++;
            }
        }
        return n;
    }

    private void substitutions() throws Exception {
        link(NanoSeqCli.input(opts,"sites"),"input.bed.gz");
        result.put("site_rows",sites(work.resolve("input.bed.gz"),false));
        var args=new ArrayList<>(List.of("-B","input.bed.gz","-O","variants.var","-U","coverage.bed"));
        var params=parameters(Set.of("-a","-b","-z","-d","-m","-n","-q","-r","-x"),Set.of("-c","-f","-i","-p","-v"));
        params.forEach((k,v)->args.addAll(List.of(k,v)));
        invoke("variantcaller",args);
        long variants=0,coverage=-1;
        try (var in=Files.newBufferedReader(expected("variants.var"))) {
            String l;
            while ((l=in.readLine())!=null) {
                if (l.startsWith("Variants\t")) variants++;
                if (l.startsWith("Coverage\t")) {
                    if (coverage!=-1) throw new IOException("Duplicate Coverage record from the substitution caller");
                    coverage=Long.parseLong(l.substring(9));
                }
            }
        }
        if (coverage<0) throw new IOException("The substitution caller omitted its coverage total");
        result.put("substitution_observations",variants); result.put("coverage",coverage);
        if (variants==0) notes.add("No substitution observations passed. Inspect coverage and filters before interpreting burden.");
        try (var in=FollowupSupport.textReader(expected("coverage.bed.gz"))) { while (in.readLine()!=null) { /* verify gzip */ } }
        promote("variants.var"); promote("coverage.bed.gz");
    }


    private void workflow() throws Exception {
        String types=opts.getOrDefault("call-types","both");
        if (!Set.of("substitutions","indels","both").contains(types)) throw new IOException("--call-types must be substitutions, indels or both");
        var stages=new ArrayList<>(List.of("cov","part","dsa"));
        if (!types.equals("indels")) stages.add("var");
        if (!types.equals("substitutions")) stages.add("indel");
        stages.add("post");
        int threads=FollowupSupport.integer(opts,"threads",1,1,Integer.MAX_VALUE);
        int jobs=FollowupSupport.integer(opts,"jobs",threads,1,threads);
        if (jobs>1 && stages.contains("var")) {
            notes.add("NanoSeq 3.5.5 can report a different genome-context-corrected burden when the partition count changes, even with identical substitution counts and opportunities. Preserve --jobs for replication and compare context counts and ratios before interpreting differences.");
        }
        Path parameters=opts.containsKey("parameters") ? NanoSeqCli.input(opts,"parameters") : null;
        if (parameters!=null) track(parameters);
        var settings=NanoSeqPipeline.settings(parameters,Set.copyOf(stages));
        String ref=reference(),normal=alignment("normal",true),duplex=alignment("duplex",true);
        // The pinned driver requires BAI/CRAI sidecars even when htslib accepts an alternative index.
        for (String name : List.of(normal,duplex)) {
            String suffix=name.endsWith(".cram") ? ".crai" : ".bai";
            if (!Files.isRegularFile(work.resolve(name+suffix))) throw new Missing("The original driver requires "+name+suffix);
        }
        try (var lines=Files.lines(work.resolve(ref+".fai"))) {
            if (lines.map(l->l.split("\t",2)[0]).anyMatch(c->!c.matches("[a-zA-Z0-9_][a-zA-Z0-9_.:+*%-]*")))
                throw new IOException("Unsupported FASTA contig name for the original shell-based driver");
        }
        if (stages.contains("var")) program("nanoseq_results_plotter.R",false);
        var base=List.of("--out",".","-R",ref,"-A",normal,"-B",duplex,"-t",String.valueOf(threads));
        var phaseArgs=new LinkedHashMap<String,List<String>>();
        for (String phase : stages) phaseArgs.put(phase,new ArrayList<>(settings.getOrDefault(phase,List.of())));
        for (String k : List.of("include","exclude")) if (opts.containsKey(k))
            phaseArgs.get("cov").addAll(List.of("--"+k,opts.get(k)));
        phaseArgs.get("part").addAll(List.of("-n",String.valueOf(jobs)));
        if (opts.containsKey("exclude-bed")) {
            link(NanoSeqCli.input(opts,"exclude-bed"),"exclude.bed.gz");
            phaseArgs.get("part").addAll(List.of("--excludeBED","exclude.bed.gz"));
        }
        for (var e : Map.of("snp-mask","-C","noise-mask","-D").entrySet()) {
            if (opts.containsKey(e.getKey())) {
                Path src=NanoSeqCli.input(opts,e.getKey());
                String alias=e.getKey()+".bed.gz";
                link(src,alias); link(Path.of(src+".tbi"),alias+".tbi");
                phaseArgs.get("dsa").addAll(List.of(e.getValue(),alias));
            } else {
                notes.add("No "+e.getKey()+" supplied. Check mask coverage before interpreting the library.");
            }
        }
        if (FollowupSupport.bool(opts,"skip-bam-checks",false)) {
            phaseArgs.get("dsa").add("--no_test");
            notes.add("Original preprocessing header checks were explicitly disabled. Verify the two libraries and their bundle tags.");
        }
        if (opts.containsKey("genome-contexts")) {
            if (!stages.contains("var")) throw new IOException("--genome-contexts requires substitution calling");
            link(NanoSeqCli.input(opts,"genome-contexts"),"genomic-contexts.tsv");
            phaseArgs.get("post").addAll(List.of("--triNuc","genomic-contexts.tsv"));
        }
        Path tree=work.resolve("tmpNanoSeq");
        result.put("stages",stages);
        for (String phase : stages) {
            var args=new ArrayList<>(base); args.add(phase); args.addAll(phaseArgs.get(phase));
            invoke("runNanoSeq.py",phase,args);
            Path dir=tree.resolve(phase);
            switch (phase) {
                case "cov" -> {
                    int n=NanoSeqPipeline.parts(dir);
                    NanoSeqPipeline.checkpoint(dir,n,".cov.bed.gz");
                    result.put("covered_contigs",n);
                }
                case "part" -> {
                    if (!Files.isRegularFile(dir.resolve("1.done")) || !Files.isRegularFile(dir.resolve("intervalsPerCPU.dat")))
                        throw new IOException("Incomplete original interval partition");
                }
                case "dsa","var","indel" -> {
                    if (NanoSeqPipeline.parts(dir)!=jobs) throw new IOException("Wrong partition count for "+phase);
                    String suffix=switch (phase) { case "dsa" -> ".dsa.bed.gz"; case "var" -> ".var"; default -> ".indel.filtered.vcf.gz"; };
                    NanoSeqPipeline.checkpoint(dir,jobs,suffix);
                    if (phase.equals("dsa")) {
                        long rows=0;
                        for (int i=1;i<=jobs;i++) {
                            Path file=dir.resolve(i+suffix);
                            if (Files.size(file)>0) rows+=sites(file,stages.contains("indel"));
                        }
                        result.put("duplex_site_rows",rows);
                    }
                }
                case "post" -> NanoSeqPipeline.collect(tree,products,stages,result,notes);
                default -> throw new AssertionError(phase);
            }
        }
    }

    private void indels() throws Exception {
        link(NanoSeqCli.input(opts,"sites"),"input.bed.gz");
        result.put("site_rows",sites(work.resolve("input.bed.gz"),true));
        String duplex=alignment("duplex",true),normal=alignment("normal",true),ref=reference();
        for (String name : List.of("samtools","bcftools","bgzip","tabix","gzip","zcat","Rscript","perl"))
            program(name,false);
        // These defaults come from runNanoSeq.py indel; calling the Perl script alone uses different thresholds.
        var params=new LinkedHashMap<>(Map.of("-rb","2","-t3","136","-t5","8","-mc","15","-vaf","0.01","-a","50","-c","0.02"));
        params.putAll(parameters(Set.of("-rb","-t3","-t5","-mc","-a"),Set.of("-vaf","-c")));
        var first=new ArrayList<>(List.of("-o","candidate.bed.gz"));
        params.forEach((k,v)->first.addAll(List.of(k,v)));
        first.add("input.bed.gz");
        invoke("indelCaller_step1.pl",first);
        invoke("indelCaller_step2.pl",List.of("-t","-o","./indels","-r",ref,"-b",duplex,"candidate.bed.gz"));
        invoke("indelCaller_step3.R",List.of(ref,"indels.vcf.gz",normal,params.get("-vaf")));
        long count=0,passed=0;
        boolean header=false;
        try (var in=FollowupSupport.textReader(expected("indels.filtered.vcf.gz"))) {
            String l;
            while ((l=in.readLine())!=null) {
                if (l.startsWith("#CHROM\tPOS\t")) header=true;
                if (l.startsWith("#")) continue;
                String[] f=l.split("\t",-1);
                if (!header || f.length<8) throw new IOException("Invalid filtered indel VCF");
                if (f[6].equals("PASS")) passed++;
                count++;
            }
        }
        if (!header) throw new IOException("Missing column header in filtered indel VCF");
        if (passed==0) notes.add("No indels have FILTER=PASS. Inspect candidate counts, matched-normal depth and regional coverage.");
        result.put("filtered_vcf_records",count); result.put("pass_indels",passed);
        for (String name : List.of("candidate.bed.gz","indels.vcf.gz","indels.filtered.vcf.gz","indels.filtered.vcf.gz.tbi")) promote(name);
    }
}
