/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.*;
import htsjdk.tribble.readers.TabixReader;
import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;
import java.util.regex.Pattern;
import java.util.zip.GZIPInputStream;

/** The original Manta 1.4.0 DNA structural-variant workflow. */
final class MantaOriginal {
    static final String HELP = """
        manta original-call --mode paired --normal NORMAL.bam --tumor TUMOR.bam --reference REF.fa --out NEW
        manta original-call --mode germline --normal SAMPLE.bam --reference REF.fa --out NEW
        manta original-call --mode germline --normals ordered-paths.tsv --reference REF.fa --out NEW
        manta original-call --mode tumor-only --tumor TUMOR.bam --reference REF.fa --out NEW
          --normal and --tumor accept indexed, coordinate-sorted BAM or CRAM.
          --normals takes one germline alignment path per line, optionally preceded by path.
          --region chr:start-end[,chr:start-end] uses 1-based inclusive coordinates.
          --regions target.bed.gz supplies a bgzip-compressed and tabix-indexed BED.
          --exome true|false --candidate-bins N --threads N --memory-gb N --timeout-seconds N
          --config-manta /path/to/bin/configManta.py --python2 /path/to/python2.7
          Output: original/results/variants contains original VCFs and tabix indexes.
          summary.tsv reports records, PASS records and sample names separately for each callset.
        """;
    private static final Set<String> KEYS=Set.of("mode","normal","tumor","normals","reference","out","region","regions","exome","candidate-bins","threads","memory-gb","timeout-seconds","config-manta","python2");
    private MantaOriginal() {}

    static int run(String op,String[] args,PrintStream out,PrintStream err) {
        if(args.length==1 && args[0].equals("--help")) {out.print(HELP);return 0;}
        try {
            if(!op.equals("original-call")) throw new IllegalArgumentException("Unknown original Manta operation "+op);
            var options=FollowupSupport.options(args,KEYS);
            return VariantScoreAnalysis.execute("Manta",op,options,out,err,(work,manifest,warnings)->analyze(options,work,manifest,warnings));
        } catch(IllegalArgumentException ex) {err.println("FAIL2. "+ex.getMessage()+". See manta --help.");return 2;}
    }
    private static Path file(Path path) throws IOException {
        Path p=path.toAbsolutePath().normalize();
        if(!Files.isReadable(p)||!Files.isRegularFile(p)) throw new NoSuchFileException(p.toString());
        return p;
    }
    private static Path input(Map<String,String> opts,String k) throws IOException {
        return file(Path.of(FollowupSupport.required(opts,k)));
    }
    private static Path runtime(Map<String,String> options,String key,String executable,Path installed) throws IOException {
        boolean config=key.equals("config-manta");
        var candidates=new ArrayList<Path>();
        if(options.containsKey(key)) candidates.add(Path.of(options.get(key)));
        else {
            candidates.add(installed);
            String path=System.getenv().getOrDefault("PATH","");
            for(String dir:path.split(Pattern.quote(File.pathSeparator))) if(!dir.isBlank()) candidates.add(Path.of(dir,executable));
        }
        for(Path p:candidates) if(Files.isRegularFile(p) && (config?Files.isReadable(p):Files.isExecutable(p))) return p.toRealPath();
        throw new VariantScoreAnalysis.Unavailable("Install "+(config?"Manta 1.4.0":"Python 2.7")+" and set --"+key+" to "+executable);
    }
    static String mode(Map<String,String> options) {
        String mode=options.getOrDefault("mode","paired");
        boolean n=options.containsKey("normal"),ns=options.containsKey("normals"),t=options.containsKey("tumor");
        switch(mode) {
            case "paired" -> {if(!n || !t || ns) throw new IllegalArgumentException("Paired mode requires --normal and --tumor");}
            case "germline" -> {if(t|| n==ns) throw new IllegalArgumentException("Germline mode requires either --normal or --normals");}
            case "tumor-only" -> {if(!t||n||ns) throw new IllegalArgumentException("Tumor-only mode requires a single --tumor");}
            default -> throw new IllegalArgumentException("Use paired, germline or tumor-only for --mode");
        }
        return mode;
    }
    private static List<Path> normals(Map<String,String> o) throws IOException {
        if(o.containsKey("normal")) return List.of(input(o,"normal"));
        if(!o.containsKey("normals")) return List.of();
        Path manifest=input(o,"normals");
        var alignments=new ArrayList<Path>();
        try(var rows=Files.newBufferedReader(manifest)) {
            for(String row;(row=rows.readLine())!=null;) {
                if(row.isBlank()||row.startsWith("#")||row.equals("path")&&alignments.isEmpty())continue;
                alignments.add(file(manifest.getParent().resolve(row)));
            }
        }
        if(alignments.isEmpty())throw new IOException("Provide at least one alignment in --normals");
        return alignments;
    }
    private static boolean flag(Map<String,String>o,String k) {
        String v=o.getOrDefault(k,"false");
        if(!v.equals("true")&&!v.equals("false")) throw new IllegalArgumentException("--"+k+" requires true or false");
        return Boolean.parseBoolean(v);
    }

    private static Map<String,Integer> reference(Path fa) throws IOException {
        Path index=Path.of(fa+".fai");
        if(!Files.isReadable(index)) throw new VariantScoreAnalysis.Unavailable("Index the reference with samtools faidx "+fa);
        Map<String,Integer> dict=new LinkedHashMap<>();
        try(var in=Files.newBufferedReader(index)) {
            for(String l;(l=in.readLine())!=null;) {
                String[] f=l.split("\t",-1);
                if(f.length<5||f[0].isBlank()) throw new IOException("Malformed FASTA .fai record");
                int len=Integer.parseInt(f[1]);
                if(len<=0||dict.putIfAbsent(f[0],len)!=null) throw new IOException("Repeated or empty FASTA contig "+f[0]);
            }
        }
        if(dict.isEmpty()) throw new IOException("Empty FASTA index");
        return dict;
    }
    private static void checkAlignment(Path p,Path ref,Map<String,Integer> dictionary,List<String> warnings) throws IOException {
        boolean cram=p.getFileName().toString().toLowerCase(Locale.ROOT).endsWith(".cram");
        if(!cram&&!p.getFileName().toString().toLowerCase(Locale.ROOT).endsWith(".bam")) throw new IOException("Supply BAM or CRAM alignment files");
        if(!Files.isRegularFile(Path.of(p+(cram?".crai":".bai")))&&!Files.isRegularFile(Path.of(p+".csi")))
            throw new VariantScoreAnalysis.Unavailable("Create the adjacent alignment index with samtools index "+p);
        try(var reader=SamReaderFactory.makeDefault().referenceSequence(ref.toFile()).validationStringency(ValidationStringency.SILENT).open(p.toFile())) {
            var header=reader.getFileHeader();
            if(header.getSortOrder()!=SAMFileHeader.SortOrder.coordinate) throw new IOException("Coordinate-sort and index "+p);
            var seq=header.getSequenceDictionary().getSequences();
            if(seq.size()!=dictionary.size()) throw new IOException("BAM/CRAM and FASTA sequence dictionaries differ in size for "+p);
            int i=0;
            for(var e:dictionary.entrySet()) {
                var s=seq.get(i++);
                if(!e.getKey().equals(s.getSequenceName())||e.getValue()!=s.getSequenceLength())
                    throw new IOException("Alignment dictionary differs from the reference at "+s.getSequenceName()+" in "+p);
            }
            var ids=new HashSet<String>();
            for(var rg:header.getReadGroups()) if(rg.getSample()!=null && !rg.getSample().isBlank())ids.add(rg.getSample());
            if(ids.size()!=1) warnings.add("WARNING. "+p.getFileName()+" contains "+ids.size()+" distinct read-group sample names. Manta treats each alignment file as one sample and labels it using the first read group or a fallback name. Check the reported VCF sample names.");
        }
    }
    static List<String> regions(String text,Map<String,Integer> dictionary) throws IOException {
        if(text==null) return List.of();
        var out=new ArrayList<String>();
        for(String item:text.split(",",-1)) {
            if(dictionary.containsKey(item)) {out.add(item);continue;}
            int colon=item.lastIndexOf(':'),dash=item.lastIndexOf('-');
            if(colon<1||dash<colon+2||!dictionary.containsKey(item.substring(0,colon))) throw new IOException("Unknown contig or malformed 1-based --region "+item);
            long start=Long.parseLong(item.substring(colon+1,dash)),end=Long.parseLong(item.substring(dash+1));
            if(start<1||end<start||end>dictionary.get(item.substring(0,colon))) throw new IOException("Out-of-bounds --region "+item);
            out.add(item);
        }
        return out;
    }
    private static void checkBed(Path bed,Map<String,Integer> dict) throws IOException {
        if(!Files.isRegularFile(Path.of(bed+".tbi"))) throw new VariantScoreAnalysis.Unavailable("Compress the BED using bgzip, then run tabix -p bed "+bed);
        int seen=0;
        try(var index=new TabixReader(bed.toString());
            var in=new BufferedReader(new InputStreamReader(new GZIPInputStream(Files.newInputStream(bed)),StandardCharsets.UTF_8))) {
            var chromosomes=index.getChromosomes();
            for(String l;(l=in.readLine())!=null;) {
                if(l.isBlank()||l.startsWith("#")) continue;
                String[] f=l.split("\t",4);
                if(f.length<3||!dict.containsKey(f[0])||!chromosomes.contains(f[0]))throw new IOException("BED contig or index does not match the reference: "+l);
                int start=Integer.parseInt(f[1]),end=Integer.parseInt(f[2]);
                if(start<0||end<=start||end>dict.get(f[0]))throw new IOException("Invalid 0-based BED interval "+l);
                seen++;
            }
        }
        if(seen==0)throw new IOException("The call-region BED is empty");
    }
    private static void process(List<String> argv,Path log,Path cwd,Map<String,String> env,long deadline) throws Exception {
        process(argv,log,cwd,env,deadline,null);
    }

    static String supplementaryReferenceError(String line) {
        String key="Split alignment segment maps to an unknown chromosome:";
        int i=line.indexOf(key);
        if(i<0)return null;
        String name=line.substring(i+key.length()).strip();
        if(name.length()>100)name=name.substring(0,100);
        return "A supplementary alignment maps to "+name+" outside the input dictionary. "
            +"Restore the complete matching alignment dictionary and FASTA, or prepare a documented regional analysis retaining only fully represented alignment records";
    }

    private static void process(List<String> argv,Path log,Path cwd,Map<String,String> env,long deadline,Path taskLog) throws Exception {
        long remaining=deadline-System.nanoTime();
        if(remaining<=0) throw new IOException("Manta workflow exceeded --timeout-seconds");
        var builder=new ProcessBuilder(argv).directory(cwd.toFile()).redirectErrorStream(true).redirectOutput(log.toFile());
        builder.environment().putAll(env);
        builder.environment().remove("PYTHONHOME");builder.environment().remove("PYTHONPATH");
        Process p=builder.start();
        try {
            long cursor=0;
            while(true) {
                if(remaining<=0)throw new IOException("Manta workflow exceeded --timeout-seconds. Check coverage and compute limits before rerunning");
                boolean done=p.waitFor(taskLog==null?remaining:Math.min(remaining,TimeUnit.SECONDS.toNanos(3)),TimeUnit.NANOSECONDS);
                if(taskLog!=null&&Files.isRegularFile(taskLog)) {
                    try(var reader=new RandomAccessFile(taskLog.toFile(),"r")) {
                        reader.seek(cursor);
                        for(String line;(line=reader.readLine())!=null;) {
                            String message=supplementaryReferenceError(line);
                            if(message!=null)throw new IOException(message);
                        }
                        cursor=reader.getFilePointer();
                    }
                }
                if(done)break;
                remaining=deadline-System.nanoTime();
            }
            if(p.exitValue()!=0) {
                var tail=new ArrayDeque<String>();
                try(var rows=Files.newBufferedReader(log)) {
                    for(String l;(l=rows.readLine())!=null;) {
                        if(l.isBlank())continue;
                        if(tail.size()==10)tail.removeFirst();
                        tail.addLast(l.length()>340?l.substring(0,340):l);
                    }
                }
                throw new IOException("Manta exited "+p.exitValue()+". "+String.join(" | ",tail));
            }
        } finally {
            if(p.isAlive()) {
                var descendants=p.descendants().toList();
                for(int i=descendants.size()-1;i>=0;i--)descendants.get(i).destroyForcibly();
                p.destroyForcibly();p.waitFor(5,TimeUnit.SECONDS);
            }
        }
    }

    record Callset(long records,long pass,long unassessed,List<String> samples,String firstChrom,int firstPos) {}
    static Callset summarize(BufferedReader reader) throws IOException {
        String header=null,firstChrom=null;
        List<String> samples=List.of();
        long n=0,pass=0,unassessed=0;int firstPos=0,columns=0;
        for(String line;(line=reader.readLine())!=null;) {
            if(line.startsWith("##"))continue;
            if(line.startsWith("#CHROM\t")) {
                if(header!=null)throw new IOException("Duplicate VCF field header");
                header=line;String[] h=line.split("\t",-1);columns=h.length;
                if(columns<8||columns==9)throw new IOException("Incomplete original VCF field header");
                if(columns>9)samples=List.copyOf(Arrays.asList(h).subList(9,columns));
                if(new HashSet<>(samples).size()!=samples.size())throw new IOException("Repeated original VCF sample labels");
                continue;
            }
            if(header==null||line.startsWith("#")||line.isBlank())throw new IOException("Unexpected data before VCF field header or malformed original VCF");
            String[] f=line.split("\t",-1);
            if(f.length!=columns||f[0].isBlank())throw new IOException("Original VCF column count or chromosome is invalid");
            int pos=Integer.parseInt(f[1]);if(pos<1)throw new IOException("Nonpositive VCF position");
            if(n==0) {firstChrom=f[0];firstPos=pos;}
            if(f[6].equals("PASS"))pass++;
            else if(f[6].equals("."))unassessed++;
            n++;
        }
        if(header==null)throw new IOException("Missing original VCF field header");
        return new Callset(n,pass,unassessed,samples,firstChrom,firstPos);
    }
    private static Set<String> expected(String mode) {
        var files=new LinkedHashSet<>(List.of("candidateSV","candidateSmallIndels"));
        if(!mode.equals("tumor-only"))files.add("diploidSV");
        if(mode.equals("paired"))files.add("somaticSV");
        if(mode.equals("tumor-only"))files.add("tumorSV");
        return files;
    }
    private static void verifyOutputs(Path original,String mode,int normalCount,List<String> warnings,Path work) throws Exception {
        Path variants=original.resolve("results/variants");
        try(var out=VariantScoreAnalysis.output(work,"summary.tsv","callset","records","pass","filtered","unassessed","samples")) {
            for(String name:expected(mode)) {
                Path vcf=variants.resolve(name+".vcf.gz");
                if(!Files.isRegularFile(vcf)||!Files.isRegularFile(Path.of(vcf+".tbi")))
                    throw new IOException("Original workflow omitted "+name+" VCF or its tabix index");
                Callset result;
                try(var rows=new BufferedReader(new InputStreamReader(new GZIPInputStream(Files.newInputStream(vcf)),StandardCharsets.UTF_8));
                    var index=new TabixReader(vcf.toString())) {
                    result=summarize(rows);
                    if(result.records()>0) {
                        var values=index.query(result.firstChrom(),result.firstPos()-1,result.firstPos());
                        if(values==null||values.next()==null)throw new IOException("Tabix could not reread the first original "+name+" locus");
                    }
                }
                int samples=switch(name) {case "diploidSV"->normalCount;case "somaticSV"->2;case "tumorSV"->1;default->0;};
                if(result.samples().size()!=samples)throw new IOException("Original "+name+" VCF has unexpected sample count "+result.samples());
                out.printRecord(name,result.records(),result.pass(),result.records()-result.pass()-result.unassessed(),result.unassessed(),String.join(",",result.samples()));
                if(result.records()==0)warnings.add("WARNING. "+name+" contains zero records. The indexed original VCF is retained. Check the call regions, input coverage and the other callsets.");
            }
        }
    }
    private static void analyze(Map<String,String> o,Path work,Map<String,Object> manifest,List<String>warnings) throws Exception {
        String mode=mode(o);
        int threads=FollowupSupport.integer(o,"threads",1,1,4096);
        int memory=FollowupSupport.integer(o,"memory-gb",4,1,1048576);
        int timeout=FollowupSupport.integer(o,"timeout-seconds",86400,1,Integer.MAX_VALUE);
        long deadline=System.nanoTime()+TimeUnit.SECONDS.toNanos(timeout);
        boolean exome=flag(o,"exome");
        Path local=Path.of(System.getProperty("user.home"),".local","opt","omicsmatic","manta");
        Path cfg=runtime(o,"config-manta","configManta.py",local.resolve("1.4.0/bin/configManta.py"));
        Path py=runtime(o,"python2","python2.7",local.resolve("python2.7"));
        Path tmp=Files.createDirectory(work.resolve("staging"));
        Path aliases=Files.createDirectory(tmp.resolve("bin"));
        Files.createSymbolicLink(aliases.resolve("python2"),py);
        Files.createSymbolicLink(aliases.resolve("python"),py);
        String path=aliases+File.pathSeparator+py.getParent()+File.pathSeparator+System.getenv().getOrDefault("PATH","");
        var env=Map.of("PATH",path,"PYTHONDONTWRITEBYTECODE","1");
        Path version=tmp.resolve("version.log");
        process(List.of(py.toString(),"-c","import sys; print('%s.%s' % sys.version_info[:2])"),version,tmp,env,deadline);
        if(!Files.readString(version).strip().equals("2.7"))throw new VariantScoreAnalysis.Unavailable("Set --python2 to the Python 2.7 interpreter required by Manta 1.4.0");
        process(List.of(py.toString(),cfg.toString(),"--version"),version,tmp,env,deadline);
        if(!Files.readString(version).strip().equals("1.4.0"))throw new VariantScoreAnalysis.Unavailable("Install Manta 1.4.0 and select its bin/configManta.py with --config-manta");
        Path reference=input(o,"reference");var dictionary=reference(reference);
        var normals=normals(o);Path tumor=o.containsKey("tumor")?input(o,"tumor"):null;
        var inputs=new ArrayList<>(normals);if(tumor!=null)inputs.add(tumor);
        var physical=new HashSet<Path>();
        for(Path p:inputs) {
            if(!physical.add(p.toRealPath()))throw new IOException("The same alignment was supplied more than once: "+p);
            checkAlignment(p,reference,dictionary,warnings);
        }
        var selection=regions(o.get("region"),dictionary);
        Path bed=o.containsKey("regions")?input(o,"regions"):null;
        if(bed!=null) checkBed(bed,dictionary);
        Path run=tmp.resolve("run");
        var config=new ArrayList<>(List.of(py.toString(),cfg.toString(),"--referenceFasta",reference.toString(),"--runDir",run.toString()));
        for(Path p:normals)config.addAll(List.of("--normalBam",p.toString()));
        if(tumor!=null)config.addAll(List.of("--tumorBam",tumor.toString()));
        if(exome)config.add("--exome");
        if(o.containsKey("candidate-bins"))config.addAll(List.of("--candidateBins",Integer.toString(FollowupSupport.integer(o,"candidate-bins",4,1,1000000))));
        for(String region:selection)config.addAll(List.of("--region",region));
        if(bed!=null)config.addAll(List.of("--callRegions",bed.toString()));
        manifest.put("manta_version","1.4.0");manifest.put("mode",mode);manifest.put("configuration_argv",config);
        process(config,work.resolve("configuration.log"),tmp,env,deadline);
        Path script=run.resolve("runWorkflow.py");
        if(!Files.isRegularFile(script))throw new IOException("Original configuration omitted runWorkflow.py");
        var workflow=List.of(py.toString(),script.toString(),"-m","local","-j",Integer.toString(threads),"-g",Integer.toString(memory));
        manifest.put("execution_argv",workflow);
        process(workflow,work.resolve("workflow.log"),tmp,env,deadline,run.resolve("workspace/pyflow.data/logs/pyflow_tasks_stderr_log.txt"));
        if(!Files.isRegularFile(run.resolve("workflow.exitcode.txt"))||!Files.readString(run.resolve("workflow.exitcode.txt")).strip().equals("0"))
            throw new IOException("Original workflow has no successful completion record");
        Path original=Files.createDirectory(work.resolve("original"));
        if(!Files.isDirectory(run.resolve("results")))throw new IOException("Original Manta workflow omitted its results directory");
        Files.move(run.resolve("results"),original.resolve("results"));
        for(String name:List.of("workflow.warning.log.txt","workflow.error.log.txt","workflow.exitcode.txt")) {
            Path f=run.resolve(name);
            if(Files.isRegularFile(f)) {
                if(!name.equals("workflow.exitcode.txt")&&Files.size(f)>0)
                    warnings.add("WARNING. Read original/"+name+" for diagnostics emitted by completed Manta.");
                Files.move(f,original.resolve(name));
            }
        }
        if(mode.equals("tumor-only"))warnings.add("WARNING. Manta 1.4.0 tumor-only mode has no matched normal or calibrated somatic score. Interpret the original tumorSV evidence and filters in that context.");
        verifyOutputs(original,mode,normals.size(),warnings,work);
        FollowupSupport.removeTree(tmp);
    }
}
