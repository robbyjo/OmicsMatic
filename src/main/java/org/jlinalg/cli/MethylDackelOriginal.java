/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.*;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;

final class MethylDackelOriginal {
    static final String HELP = """
        methyldackel original-extract|original-mbias|original-per-read --reference FASTA --bam BAM|CRAM --out NEW
        methyldackel original-merge-context --reference FASTA --calls six-column.bedGraph[.gz] --out NEW
          --executable FILE   MethylDackel 0.5.2 (default user-local runtime or PATH)
          --min-mapq N --min-baseq N --region CHR[:START-END] --regions BED --keep-strand true|false
          --threads N --ignore-flags MASK --require-flags MASK --timeout-seconds N
          extract/mbias: --contexts CpG,CHG,CHH --keep-duplicates BOOL --keep-singletons BOOL --keep-discordant BOOL
          extract: --merge-context BOOL --format bedgraph|methylkit --min-depth N --ot A,B,C,D (also --ob/--ctot/--ctob)
          mbias: --no-svg BOOL. Text bias output is always written (P174 study mode).
          Require the original adjacent .fai and BAM/CRAM index. See docs/literature/methyldackel/ORIGINAL.md.
        """;
    private static final Set<String> BASE=Set.of("out","reference","executable","timeout-seconds");
    private static final Set<String> READ=Set.of("bam","min-mapq","min-baseq","threads","region","regions","keep-strand","ignore-flags","require-flags");
    private static final Set<String> CALL=Set.of("contexts","keep-duplicates","keep-singletons","keep-discordant");
    private static final Set<String> EXTRACT=Set.of("min-depth","merge-context","format","ot","ob","ctot","ctob");
    private MethylDackelOriginal() {}

    static int run(String op, String[] args, PrintStream out, PrintStream err) {
        if (args.length==1 && args[0].equals("--help")) { out.print(HELP); return 0; }
        try {
            Set<String> allowed=new HashSet<>(BASE);
            if (op.equals("original-merge-context")) allowed.add("calls");
            else {
                allowed.addAll(READ);
                switch(op) {
                    case "original-extract" -> { allowed.addAll(CALL); allowed.addAll(EXTRACT); }
                    case "original-mbias" -> { allowed.addAll(CALL); allowed.add("no-svg"); }
                    case "original-per-read" -> { }
                    default -> throw new IllegalArgumentException("Unknown original operation "+op);
                }
            }
            Map<String,String> options=FollowupSupport.options(args,allowed);
            return VariantScoreAnalysis.execute("MethylDackel",op,options,out,err,
                (work,manifest,warnings)->analyze(op,options,work,manifest,warnings));
        } catch(IllegalArgumentException ex) {
            err.println("FAIL2. "+ex.getMessage()+". See methyldackel --help."); return 2;
        }
    }

    private static Path file(String supplied) throws IOException {
        Path path=Path.of(supplied).toAbsolutePath().normalize();
        if(!Files.isRegularFile(path)) throw new NoSuchFileException(path.toString());
        return path;
    }

    private static Path executable(Map<String,String> options) throws IOException {
        String value=options.get("executable");
        Path local=Path.of(System.getProperty("user.home"),".local","opt","omicsmatic","methyldackel","0.5.2","bin","MethylDackel");
        if(value==null && Files.isExecutable(local)) return local;
        if(value==null) value="MethylDackel";
        if(Path.of(value).isAbsolute() || value.contains("/") || value.contains("\\")) {
            Path path=Path.of(value).toAbsolutePath();
            if(Files.isRegularFile(path) && Files.isExecutable(path)) return path;
        } else {
            for(String dir:System.getenv().getOrDefault("PATH","").split(java.util.regex.Pattern.quote(File.pathSeparator))) {
                if(dir.isBlank()) continue;
                Path path=Path.of(dir).resolve(value);
                if(Files.isRegularFile(path) && Files.isExecutable(path)) return path.toAbsolutePath();
            }
        }
        throw new VariantScoreAnalysis.Unavailable("Install MethylDackel 0.5.2 or supply its executable with --executable");
    }

    private static void invoke(List<String> args,Path work,Path stdout,Path stderr,int timeout,boolean version) throws Exception {
        Process proc=new ProcessBuilder(args).directory(work.toFile()).redirectOutput(stdout.toFile()).redirectError(stderr.toFile()).start();
        try {
            if(!proc.waitFor(timeout,TimeUnit.SECONDS)) {
                stop(proc); throw new IOException("MethylDackel exceeded --timeout-seconds; increase it or restrict the requested region");
            }
        } catch(InterruptedException ex) { stop(proc); throw ex; }
        if(proc.exitValue()!=0) {
            String message;
            try(var lines=Files.lines(stderr)) { message=lines.filter(l->!l.isBlank()).reduce((a,b)->b).orElse("Check the source input and options"); }
            if(version) throw new VariantScoreAnalysis.Unavailable("MethylDackel could not start: "+message+"; restore the executable and its HTSlib dependencies");
            throw new IOException("MethylDackel exited "+proc.exitValue()+": "+message);
        }
    }

    private static void stop(Process proc) {
        var children=proc.descendants().toList();
        proc.destroyForcibly();
        for(var handle:children) if(handle.isAlive()) handle.destroyForcibly();
    }

    private static void analyze(String op,Map<String,String> opt,Path work,Map<String,Object> manifest,List<String> warnings) throws Exception {
        work=work.toAbsolutePath();
        Path ref=file(FollowupSupport.required(opt,"reference"));
        Path fai=file(ref+".fai");
        Map<String,Integer> contigs=readIndex(fai);
        boolean merge=op.equals("original-merge-context"),extract=op.equals("original-extract"),bias=op.equals("original-mbias");
        Path input=file(FollowupSupport.required(opt,merge?"calls":"bam"));
        Path exe=executable(opt);
        int timeout=FollowupSupport.integer(opt,"timeout-seconds",7200,1,604800);
        invoke(List.of(exe.toString(),"--version"),work,work.resolve("version.txt"),work.resolve("version.stderr"),Math.min(timeout,30),true);
        String version=Files.readString(work.resolve("version.txt")).strip();
        if(!version.startsWith("0.5.2 (using HTSlib version ") || !version.endsWith(")"))
            throw new VariantScoreAnalysis.Unavailable("Expected original MethylDackel 0.5.2; detected "+version);
        if(!version.equals("0.5.2 (using HTSlib version 1.11)"))
            warnings.add("WARNING. This runtime reports "+version+". P174 pinned HTSlib 1.11.");
        String mode=merge?"mergeContext":extract?"extract":bias?"mbias":"perRead";
        List<String> args=new ArrayList<>(List.of(exe.toString(),mode));
        Set<String> contexts=new LinkedHashSet<>();
        String format=opt.getOrDefault("format","bedgraph");
        Path stdout=work.resolve(bias?"mbias.tsv":"stdout.log");
        if(merge) {
            Path staged=work.resolve("merge-input.bedGraph");
            validateCalls(input,staged,contigs);
            args.addAll(List.of("-o","merged.bedGraph",ref.toString(),staged.toString()));
        } else {
            checkAlignment(input,ref,contigs,opt.get("region"),warnings);
            readOptions(opt,contigs,args,warnings);
            if(extract || bias) {
                for(String context:opt.getOrDefault("contexts","CpG").split(",",-1)) {
                    if(!Set.of("CpG","CHG","CHH").contains(context) || !contexts.add(context))
                        throw new IOException("--contexts expects unique CpG,CHG,CHH names");
                }
                if(!contexts.contains("CpG")) args.add("--noCpG");
                if(contexts.contains("CHG")) args.add("--CHG");
                if(contexts.contains("CHH")) args.add("--CHH");
                flag(opt,"keep-duplicates","--keepDupes",args);flag(opt,"keep-singletons","--keepSingleton",args);
                flag(opt,"keep-discordant","--keepDiscordant",args);
            }
            if(extract) {
                if(!format.equals("bedgraph") && !format.equals("methylkit")) throw new IOException("--format must be bedgraph or methylkit");
                if(format.equals("methylkit")) {
                    if(FollowupSupport.bool(opt,"merge-context",false)) throw new IOException("The original methylKit output requires unmerged calls");
                    args.add("--methylKit");
                }
                flag(opt,"merge-context","--mergeContext",args);
                number(opt,args,"min-depth","-d",1,Integer.MAX_VALUE);
                for(String strand:List.of("ot","ob","ctot","ctob")) if(opt.containsKey(strand)) {
                    String bounds=opt.get(strand);
                    if(!bounds.matches("\\d+(,\\d+){3}")) throw new IOException("--"+strand+" requires four comma-separated nonnegative read bounds");
                    for(String v:bounds.split(",")) Integer.parseInt(v);
                    args.addAll(List.of("--"+strand.toUpperCase(Locale.ROOT),bounds));
                }
                args.addAll(List.of("-o","calls",ref.toString(),input.toString()));
            } else if(bias) {
                args.add("--txt"); flag(opt,"no-svg","--noSVG",args); args.addAll(List.of(ref.toString(),input.toString(),"bias"));
            } else args.addAll(List.of("-o","per-read.tsv",ref.toString(),input.toString()));
        }
        invoke(args,work,stdout,work.resolve("stderr.log"),timeout,false);
        Map<String,Long> rows=new LinkedHashMap<>();
        if(merge) {
            Files.delete(work.resolve("merge-input.bedGraph")); rows.put("merged.bedGraph",validateOutput(work.resolve("merged.bedGraph"),"bedgraph"));
        } else if(extract) {
            for(String context:contexts) {
                String name="calls_"+context+(format.equals("bedgraph")?".bedGraph":".methylKit");
                rows.put(name,validateOutput(work.resolve(name),format));
            }
        } else {
            String name=bias?"mbias.tsv":"per-read.tsv";rows.put(name,validateOutput(work.resolve(name),bias?"bias":"read"));
        }
        for(var table:rows.entrySet()) if(table.getValue()==0)
            warnings.add("WARNING. "+table.getKey()+" has no reported records. Check read coverage, context and filters before interpreting this output.");
        manifest.put("version",version); manifest.put("mode",mode);manifest.put("output_data_rows",rows);
        manifest.put("reference_sha256",FollowupSupport.hash(ref));manifest.put("reference_index_sha256",FollowupSupport.hash(fai));
        manifest.put("input_sha256",FollowupSupport.hash(input));manifest.put("arguments",args);
    }

    private static void number(Map<String,String> opt,List<String> args,String key,String upstream,int low,int high) {
        if(opt.containsKey(key)) args.addAll(List.of(upstream,Integer.toString(FollowupSupport.integer(opt,key,low,low,high))));
    }
    private static void flag(Map<String,String> opt,String key,String upstream,List<String> args) {
        if(FollowupSupport.bool(opt,key,false)) args.add(upstream);
    }

    private static Map<String,Integer> readIndex(Path index) throws IOException {
        Map<String,Integer> contigs=new LinkedHashMap<>();
        try(var in=Files.newBufferedReader(index)) {
            for(String line;(line=in.readLine())!=null;) {
                String[] f=line.split("\t",-1);
                if(f.length<5 || f[0].isBlank() || Integer.parseInt(f[1])<=0 || contigs.put(f[0],Integer.parseInt(f[1]))!=null)
                    throw new IOException("Invalid or duplicate FASTA index entry in "+index);
            }
        }
        if(contigs.isEmpty()) throw new IOException("The FASTA index is empty");
        return contigs;
    }

    static void readOptions(Map<String,String> opt,Map<String,Integer> contigs,List<String> args,List<String> warnings) throws IOException {
        number(opt,args,"min-mapq","-q",0,255);number(opt,args,"min-baseq","-p",1,255);number(opt,args,"threads","-@",1,128);
        for(String key:List.of("ignore-flags","require-flags")) if(opt.containsKey(key)) {
            String token=opt.get(key);int value=token.matches("0[xX][0-9a-fA-F]+")?Integer.parseInt(token.substring(2),16):Integer.parseInt(token);
            if(value<0||value>65535) throw new IOException("--"+key+" must be a valid SAM bit mask");
            if(value!=0 && (token.startsWith("0x") || token.startsWith("0X")))
                warnings.add("WARNING. MethylDackel 0.5.2 interprets hexadecimal --"+key+" "+token+" as zero. Supply decimal "+value+" to apply this SAM flag mask and rerun.");
            args.addAll(List.of(key.equals("ignore-flags")?"-F":"-R",token));
        }
        if(opt.containsKey("region")) {
            String region=opt.get("region");
            if(!contigs.containsKey(region)) {
                int sep=region.lastIndexOf(':');
                if(sep<=0 || !contigs.containsKey(region.substring(0,sep))) throw new IOException("Unrecognized --region contig");
                String[] range=region.substring(sep+1).replace(",","").split("-",-1);
                if(range.length<1 || range.length>2) throw new IOException("Invalid region; use CHR:START-END");
                long start=Long.parseLong(range[0]),end=range.length==1?start:Long.parseLong(range[1]);
                if(start<=0 || end<start || end>contigs.get(region.substring(0,sep))) throw new IOException("Region falls outside the reference");
            }
            args.addAll(List.of("-r",region));
        }
        if(opt.containsKey("regions")) {
            Path bed=file(opt.get("regions"));
            try(var lines=FollowupSupport.textReader(bed)) {
                for(String line;(line=lines.readLine())!=null;) {
                    if(line.isBlank()||line.startsWith("#")||line.startsWith("track ")||line.startsWith("browser ")) continue;
                    String[] f=line.split("\\s+");
                    if(f.length<3 || !contigs.containsKey(f[0])) throw new IOException("Invalid BED interval or reference contig");
                    long start=Long.parseLong(f[1]),end=Long.parseLong(f[2]);
                    if(start<0 || end<=start || end>contigs.get(f[0])) throw new IOException("BED interval outside reference");
                }
            }
            args.addAll(List.of("-l",bed.toString()));
        }
        if(FollowupSupport.bool(opt,"keep-strand",false)) {
            if(!opt.containsKey("regions")) throw new IOException("--keep-strand requires a BED file via --regions");
            args.add("--keepStrand");
        }
    }

    private static void checkAlignment(Path input,Path reference,Map<String,Integer> contigs,String region,List<String> warnings) throws IOException {
        String name=input.getFileName().toString();
        String suffix=name.toLowerCase(Locale.ROOT).endsWith(".cram")?".crai":".bai";
        int dot=name.lastIndexOf('.');
        var candidates=new ArrayList<>(List.of(Path.of(input+suffix),Path.of(input+".csi")));
        if(dot>=0) {
            candidates.add(input.resolveSibling(name.substring(0,dot)+suffix));
            candidates.add(input.resolveSibling(name.substring(0,dot)+".csi"));
        }
        if(candidates.stream().noneMatch(p->Files.isRegularFile(p)))
            throw new VariantScoreAnalysis.Unavailable("Alignment index is missing for "+input+"; create it with samtools index");
        String active=region==null?null:contigs.containsKey(region)?region:region.split(":")[0];
        try(var reader=SamReaderFactory.makeDefault().validationStringency(ValidationStringency.SILENT)
                .referenceSequence(reference.toFile()).open(input.toFile())) {
            var header=reader.getFileHeader();
            if(header.getSortOrder()==SAMFileHeader.SortOrder.unsorted || header.getSortOrder()==SAMFileHeader.SortOrder.queryname)
                throw new IOException("The alignment header requires coordinate sorting. Run samtools sort and index");
            if(header.getSortOrder()!=SAMFileHeader.SortOrder.coordinate)
                warnings.add("WARNING. The alignment header does not declare coordinate sort order. Verify it before interpreting calls.");
            boolean matched=false;
            for(var seq:header.getSequenceDictionary().getSequences()) {
                if(active!=null && !active.equals(seq.getSequenceName())) continue;
                if(!Objects.equals(contigs.get(seq.getSequenceName()),seq.getSequenceLength()))
                    throw new IOException("BAM/CRAM and FASTA sequence names or lengths differ for "+seq.getSequenceName());
                matched=true;
            }
            if(!matched) throw new IOException("No matching contig in the alignment and reference");
        }
    }

    private static long nonnegative(String value) throws IOException {
        long n=Long.parseLong(value);if(n<0) throw new IOException("Negative coordinate or count");return n;
    }

    static void validateCalls(Path input,Path staged,Map<String,Integer> contigs) throws IOException {
        String previous=null;long last=-1;
        Set<String> seen=new HashSet<>();
        try(var in=FollowupSupport.textReader(input); var out=Files.newBufferedWriter(staged)) {
            for(String line;(line=in.readLine())!=null;) {
                if(line.isBlank()||line.startsWith("#")||line.startsWith("track ")||line.startsWith("browser ")) continue;
                String[] f=line.split("\t",-1);
                if(f.length!=6 || !contigs.containsKey(f[0])) throw new IOException("Expected six-column original bedGraph with a recognized contig");
                long start=nonnegative(f[1]),end=nonnegative(f[2]),pct=nonnegative(f[3]),m=nonnegative(f[4]),u=nonnegative(f[5]);
                if(end!=start+1 || end>contigs.get(f[0]) || pct>100 || m>Integer.MAX_VALUE || u>Integer.MAX_VALUE || m+u==0)
                    throw new IOException("Expected an unmerged single-cytosine call with a valid percentage and nonzero coverage");
                if(!f[0].equals(previous)) {
                    if(!seen.add(f[0])) throw new IOException("Input calls revisit a completed chromosome");
                    previous=f[0];last=-1;
                }
                if(start<last) throw new IOException("Input calls are not coordinate sorted");
                last=start;out.write(line);out.newLine();
            }
        }
    }

    private static long validateOutput(Path path,String format) throws IOException {
        if(!Files.isRegularFile(path)) throw new IOException("MethylDackel omitted expected output "+path.getFileName());
        long rows=0;
        try(var in=Files.newBufferedReader(path)) {
            if(!format.equals("read")) {
                String header=in.readLine();
                boolean ok=header!=null && switch(format) {
                    case "bedgraph" -> header.startsWith("track type=\"bedGraph\"");
                    case "methylkit" -> header.equals("chrBase\tchr\tbase\tstrand\tcoverage\tfreqC\tfreqT");
                    case "bias" -> header.equals("Strand\tRead\tPosition\tnMethylated\tnUnmethylated");
                    default -> false;
                };
                if(!ok) throw new IOException("Missing or unexpected header in "+path.getFileName());
            }
            for(String line;(line=in.readLine())!=null;) {
                String[] f=line.split("\t",-1);
                if(f.length!=(format.equals("bedgraph")?6:format.equals("methylkit")?7:5)) throw new IOException("Incomplete row in "+path.getFileName());
                switch(format) {
                    case "bedgraph" -> {
                        if(f[0].isEmpty() || nonnegative(f[1])>=nonnegative(f[2]) || nonnegative(f[3])>100) throw new IOException("Invalid original bedGraph call");
                        nonnegative(f[4]);nonnegative(f[5]);
                    }
                    case "bias" -> {
                        if(!Set.of("OT","OB","CTOT","CTOB").contains(f[0]) || !Set.of("1","2").contains(f[1]) || nonnegative(f[2])==0)
                            throw new IOException("Invalid M-bias orientation or read coordinate");
                        nonnegative(f[3]);nonnegative(f[4]);
                    }
                    case "methylkit" -> {nonnegative(f[2]);nonnegative(f[4]);percent(f[5]);percent(f[6]);}
                    case "read" -> {nonnegative(f[2]);percent(f[3]);nonnegative(f[4]);}
                    default -> throw new IOException("Unknown source output format");
                }
                rows++;
            }
        }
        return rows;
    }
    private static void percent(String text) throws IOException {
        double value=Double.parseDouble(text);
        if(!Double.isFinite(value)|| value<0 || value>100) throw new IOException("Invalid original methylation percentage");
    }
}
