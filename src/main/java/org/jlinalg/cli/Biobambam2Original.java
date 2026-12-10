/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.*;
import htsjdk.samtools.util.BlockCompressedInputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;

/** Bounded original biobambam2 BAM transformations. */
final class Biobambam2Original {
    private Biobambam2Original() {}
    static final String SETUP = "Use tools/literature/biobambam2/install_original.py or supply the matching release with --bin-dir or BIOBAMBAM2_BIN_DIR. See docs/literature/biobambam2/ORIGINAL.md.";
    static final String HELP = """
        biobambam2 find-original --bam FILE [--clip --adapters-bam FILE --threads N] --out NEW
          Run bamadapterfind. Supply adjacent mates in read1,read2 order for overlap detection.
          Default tags detected adapters; --clip also clips them to qs/qq as the original does.
        biobambam2 clip-original --bam TAGGED --out NEW
          Run bamadapterclip using original as/a3 tags and retain clipped bases/qualities.
        biobambam2 reset-original --bam FILE --out NEW
          Run bamreset resetaux=0. Preserves aux fields, drops original secondary/supplementary records.
        biobambam2 auxmerge-original --bam ALIGNED --source-bam PREALIGNMENT --out NEW
          Run bam12auxmerge for single, zero-based ascending rank prefixes (e.g. 0_name).
          Restore source tags and reinsert clipped bases using P056's target alignment settings.
        biobambam2 mark-original --bam FILE [--engine bammarkduplicates|bamsormadup|study-stream]
          [--threads N] [--index] [--version 2.0.79|2.0.76] --out NEW
          study-stream uses 2.0.79 coordinate bamsormadup followed by bamstreamingmarkduplicates.
          It also writes sorted.bam and sort-metrics.txt. Generic bammarkduplicates (default)
          marks in input order. --index also writes reads.bam.bai for coordinate-sorted generic input.
          All marking modes write metrics.txt. Use 2.0.76 for generic marking.
        All commands output reads.bam and records.tsv and accept --level -1..9,
          --bin-dir DIR and --timeout-seconds N. Default version 2.0.79. Missing executables
          or inputs give SKIP3; malformed data or program failure gives FAIL2. See WARNINGS.md.
        """;
    private static final Set<String> OPS=Set.of("find-original","clip-original","mark-original","reset-original","auxmerge-original");
    static int run(String op,String[] args,PrintStream out,PrintStream err) {
        if(args.length==0 || (args.length==1 && Set.of("--help","-h","help").contains(args[0]))){out.print(HELP);return 0;}
        try {
            if(!OPS.contains(op)) throw new IllegalArgumentException("Unknown original biobambam2 operation "+op);
            var allowed=new HashSet<>(Set.of("bam","bin-dir","out","level","timeout-seconds","version"));
            if(op.equals("find-original")) allowed.addAll(Set.of("threads","adapters-bam"));
            if(op.equals("mark-original")) allowed.addAll(Set.of("engine","threads"));
            if(op.equals("auxmerge-original")) allowed.add("source-bam");
            var values=new ArrayList<String>();var flags=new LinkedHashSet<String>();
            for(String arg:args) {
                if((op.equals("find-original") && arg.equals("--clip")) || (op.equals("mark-original") && arg.equals("--index"))) {
                    if(!flags.add(arg.substring(2))) throw new IllegalArgumentException("Duplicate "+arg);
                } else values.add(arg);
            }
            var opts=FollowupSupport.options(values.toArray(String[]::new),allowed);
            flags.forEach(key->opts.put(key,"true"));
            return VariantScoreAnalysis.execute("biobambam2",op,opts,out,err,(dir,manifest,warnings)->execute(op,opts,dir,manifest,warnings));
        }catch(IllegalArgumentException ex){err.println("FAIL2. "+ex.getMessage());return 2;}
    }
    private static Path input(Map<String,String> opts,String key)throws IOException {
        Path p=Path.of(FollowupSupport.required(opts,key)).toAbsolutePath().normalize();
        if(!Files.isRegularFile(p))throw new VariantScoreAnalysis.Unavailable("Missing --"+key+" file "+p);
        return p;
    }
    private record Counts(long records,long mapped,long duplicate,long tagged,long clipped,long nonprimary,long outsidePairs) {
        String row(String stage){return stage+"\t"+records+"\t"+mapped+"\t"+duplicate+"\t"+tagged+"\t"+clipped+"\t"+nonprimary+"\t"+outsidePairs+"\n";}
    }
    private static Counts count(Path p,boolean ranks,boolean requireCoordinateOrder,List<String> warnings)throws IOException {
        var end=BlockCompressedInputStream.checkTermination(p);
        if(end==BlockCompressedInputStream.FileTermination.DEFECTIVE)throw new IOException("Truncated or invalid BGZF BAM: "+p.getFileName());
        if(end==BlockCompressedInputStream.FileTermination.HAS_HEALTHY_LAST_BLOCK)
            warnings.add("BAM "+p.getFileName()+" has no terminal BGZF marker. Confirm the file is complete.");
        long n=0,mapped=0,dup=0,tags=0,clipped=0,nonprimary=0,orphans=0,priorRank=-1;
        String pending=null;boolean firstMate=false;
        try(var r=SamReaderFactory.makeDefault().validationStringency(ValidationStringency.SILENT).open(p)){
            if(r.type()!=SamReader.Type.BAM_TYPE)throw new IOException("Supply BAM format: "+p.getFileName());
            var coordinateOrder=new SAMRecordCoordinateComparator();
            SAMRecord previous=null;
            for(var record:r){
                if(requireCoordinateOrder){
                    if(previous!=null && coordinateOrder.fileOrderCompare(previous,record)>0)
                        throw new IOException("Coordinate-sort the BAM before requesting the original duplicate index");
                    previous=record;
                }
                n++;
                if(!record.getReadUnmappedFlag())mapped++;
                if(record.getDuplicateReadFlag())dup++;
                if(record.hasAttribute("as")||record.hasAttribute("a3"))tags++;
                if(record.hasAttribute("qs"))clipped++;
                if(record.isSecondaryOrSupplementary())nonprimary++;
                String name=record.getReadName();
                if(ranks){
                    int i=name.indexOf('_');
                    if(i<1||i==name.length()-1||!name.substring(0,i).chars().allMatch(ch->ch>='0'&&ch<='9'))
                        throw new IOException("Missing zero-based rank_name on aligned BAM. Preserve original ranks through the aligner and bam12split");
                    long rank=Long.parseLong(name.substring(0,i));
                    if(rank<priorRank)throw new IOException("Decreasing aligned BAM rank. Use the original read order before auxmerge");
                    priorRank=rank;
                }
                if(pending!=null){
                    if(record.getReadPairedFlag()&&name.equals(pending)&&firstMate&&record.getSecondOfPairFlag()){pending=null;continue;}
                    orphans++;pending=null;
                }
                if(record.getReadPairedFlag()){pending=name;firstMate=record.getFirstOfPairFlag();}
            }
        }
        return new Counts(n,mapped,dup,tags,clipped,nonprimary,orphans+(pending==null?0:1));
    }
    static int invoke(List<String> cmd,Path input,Path output,Path log,Path dir,int timeout,String setup)throws Exception {
        var builder=new ProcessBuilder(cmd).directory(dir.toFile());
        if(input!=null)builder.redirectInput(input.toFile());
        if(output==null)builder.redirectErrorStream(true).redirectOutput(log.toFile());
        else builder.redirectOutput(output.toFile()).redirectError(log.toFile());
        Process job;
        try{job=builder.start();}catch(IOException e){throw new VariantScoreAnalysis.Unavailable("Cannot start "+cmd.get(0)+". "+setup);}
        try{
            if(input==null)job.getOutputStream().close();
            if(!job.waitFor(timeout,TimeUnit.SECONDS))throw new IOException("Timed out running "+Path.of(cmd.get(0)).getFileName()+". Check resources or increase --timeout-seconds");
        }finally{
            if(job.isAlive()){OwnedProcesses.descendants(job).forEach(ProcessHandle::destroyForcibly);job.destroyForcibly();job.waitFor(10,TimeUnit.SECONDS);}
        }
        return job.exitValue();
    }
    static void process(List<String> cmd,Path input,Path output,Path log,Path dir,int timeout,String probeVersion)throws Exception {
        int exit=invoke(cmd,input,output,log,dir,timeout,SETUP);
        if(probeVersion!=null){
            try(var lines=Files.lines(log)){
                if(exit!=0||lines.noneMatch(s->s.trim().equals("This is biobambam2 version "+probeVersion+".")))
                    throw new VariantScoreAnalysis.Unavailable("Expected "+Path.of(cmd.get(0)).getFileName()+" from biobambam2 "+probeVersion+". "+SETUP);
            }
        }else if(exit!=0){
            try(var lines=Files.lines(log)){
                var last=new ArrayDeque<String>();
                boolean openLimit=false;
                for (Iterator<String> rows=lines.iterator(); rows.hasNext();) {
                    String line=rows.next();
                    if (line.toLowerCase(Locale.ROOT).contains("too many open files")) openLimit=true;
                    if (!line.isBlank()) {
                        if (last.size()==4) last.removeFirst();
                        last.addLast(line);
                    }
                }
                String recovery=openLimit ? " The process exhausted the open-file limit. Check ulimit -Sn and ulimit -Hn. Raise the soft limit if permitted (for example, ulimit -Sn 16384) or use fewer threads." : "";
                throw new IOException(Path.of(cmd.get(0)).getFileName()+" exited "+exit+". "+String.join(" ",last)+recovery);
            }
        }
    }
    private record Stage(String binary,List<String> keys,Path input,Path output){}
    private static void execute(String op,Map<String,String> o,Path dir,Map<String,Object> manifest,List<String> warnings)throws Exception {
        int level=FollowupSupport.integer(o,"level",-1,-1,9),threads=FollowupSupport.integer(o,"threads",1,1,256);
        int timeout=FollowupSupport.integer(o,"timeout-seconds",86400,1,604800);
        String engine=o.getOrDefault("engine","bammarkduplicates"),version=o.getOrDefault("version","2.0.79");
        if(!Set.of("bammarkduplicates","bamsormadup","study-stream").contains(engine))throw new IllegalArgumentException("Unknown --engine "+engine);
        if(!Set.of("2.0.79","2.0.76").contains(version))throw new IllegalArgumentException("Choose --version 2.0.79 or 2.0.76");
        if(version.equals("2.0.76")&&(!op.equals("mark-original")||!engine.equals("bammarkduplicates")))
            throw new IllegalArgumentException("Version 2.0.76 is qualified for mark-original --engine bammarkduplicates");
        if(o.containsKey("index") && !engine.equals("bammarkduplicates"))throw new IllegalArgumentException("--index is supported for the generic bammarkduplicates engine");
        Path in=input(o,"bam"),result=dir.resolve("reads.bam"),sorted=dir.resolve("sorted.bam");
        Path temp=Files.createDirectory(dir.resolve("scratch"));
        var stages=new ArrayList<Stage>();var keys=new ArrayList<>(List.of("level="+level,"verbose=0"));
        Counts before=count(in,op.equals("auxmerge-original"),o.containsKey("index"),warnings);
        manifest.put("input_bam_sha256",FollowupSupport.hash(in));
        switch(op){
            case "find-original" -> {
                keys.add("threads="+threads);keys.add("clip="+(o.containsKey("clip")?1:0));
                if(o.containsKey("adapters-bam")){
                    Path adapters=input(o,"adapters-bam");keys.add("adaptersbam="+adapters);manifest.put("adapter_bam_sha256",FollowupSupport.hash(adapters));
                }
                if(before.outsidePairs()>0)warnings.add("Some paired records lack an immediately adjacent read1/read2 mate in this order. Use name-collated read1/read2 input for the original overlap test.");
                stages.add(new Stage("bamadapterfind",keys,in,result));
            }
            case "clip-original" -> {
                if(before.tagged()==0)warnings.add("No as/a3 adapter length tags were present. Run find-original to identify adapters before clipping.");
                stages.add(new Stage("bamadapterclip",keys,in,result));
            }
            case "reset-original" -> {keys.add("resetaux=0");stages.add(new Stage("bamreset",keys,in,result));}
            case "auxmerge-original" -> {
                Path source=input(o,"source-bam");manifest.put("prealignment_bam_sha256",FollowupSupport.hash(source));
                keys.addAll(List.of("rankstrip=1","ranksplit=0","zztoname=0","clipreinsert=1","sanity=1",source.toString()));
                stages.add(new Stage("bam12auxmerge",keys,in,result));
            }
            case "mark-original" -> {
                if(engine.equals("bammarkduplicates")){
                    keys.addAll(List.of("markthreads="+threads,"I="+in,"O="+result.toAbsolutePath(),"M=metrics.txt","tmpfile="+temp.resolve("mark").toAbsolutePath()));
                    if(o.containsKey("index"))keys.addAll(List.of("index=1","indexfilename=reads.bam.bai","rmdup=0"));
                    stages.add(new Stage(engine,keys,null,null));
                }else{
                    boolean chain=engine.equals("study-stream");
                    keys.addAll(List.of("threads="+threads,"SO=coordinate","fixmate=1","adddupmarksupport=1",
                        "tmpfile="+temp.resolve("sort").toAbsolutePath(),"M="+(chain?"sort-metrics.txt":"metrics.txt")));
                    stages.add(new Stage("bamsormadup",keys,in,chain?sorted:result));
                    if(chain)stages.add(new Stage("bamstreamingmarkduplicates",List.of("level="+level,"verbose=0","M=metrics.txt",
                        "tmpfile="+temp.resolve("stream").toAbsolutePath()),sorted,result));
                }
            }
            default -> throw new IllegalArgumentException("Unknown operation "+op);
        }
        String bins=o.getOrDefault("bin-dir",System.getenv().getOrDefault("BIOBAMBAM2_BIN_DIR",""));
        var commands=new ArrayList<List<String>>();
        for(var stage:stages){
            String exe=bins.isEmpty()?stage.binary():Path.of(bins).toAbsolutePath().normalize().resolve(stage.binary()).toString();
            process(List.of(exe,"--version"),null,null,temp.resolve(stage.binary()+".version"),dir,30,version);
            var cmd=new ArrayList<String>();cmd.add(exe);cmd.addAll(stage.keys());commands.add(cmd);
            process(cmd,stage.input(),stage.output(),dir.resolve(stage.binary()+".log"),dir,timeout,null);
        }
        manifest.put("original_version",version);manifest.put("original_commands",commands);
        Counts after=count(result,false,false,warnings);
        long expected=op.equals("reset-original")?before.records()-before.nonprimary():before.records();
        if(after.records()!=expected)throw new IOException("Unexpected output count "+after.records()+" for "+expected+" eligible input alignments");
        String summary="stage\trecords\tmapped\tduplicate_flagged\tas_or_a3_tagged\tqs_tagged\tsecondary_or_supplementary\tpaired_records_outside_read1_read2_order\n"+before.row("input");
        if(Files.isRegularFile(sorted))summary+=count(sorted,false,false,warnings).row("sorted");
        Files.writeString(dir.resolve("records.tsv"),summary+after.row("output"));
        if(op.equals("mark-original")&&(!Files.isRegularFile(dir.resolve("metrics.txt"))||Files.size(dir.resolve("metrics.txt"))==0))
            throw new IOException("Original duplicate metrics missing");
        if(o.containsKey("index")){
            Path index=dir.resolve("reads.bam.bai");
            if(!Files.isRegularFile(index))throw new IOException("Original BAM index missing");
            try(var input=Files.newInputStream(index)){
                if(!Arrays.equals(input.readNBytes(4),new byte[]{66,65,73,1}))throw new IOException("Original BAI header invalid");
            }
        }
        FollowupSupport.removeTree(temp);
    }
}
