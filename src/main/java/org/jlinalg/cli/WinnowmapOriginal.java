/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.SamReaderFactory;
import htsjdk.samtools.ValidationStringency;
import org.jlinalg.sequence.FastqIO;
import org.jlinalg.sequence.PafAlignments;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.StandardOpenOption;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.concurrent.TimeUnit;
import java.util.regex.Pattern;

/** Repeat-aware alignment with authentic Winnowmap 2.03 and its bundled meryl. */
final class WinnowmapOriginal {
    static final String ALIGN_HELP = """
            winnowmap align-original --reference REF.fa[.gz] --query READS.fa[.gz]|READS.fq[.gz]
              --repeats repetitive-kmers.txt --preset map-pb|map-ont|asm20|default --out NEW
              [--format paf|sam --threads N --cigar true|false --executable FILE --timeout-seconds N]
            Winnowmap 2.03: map-pb for HiFi, map-ont for nanopore, asm20 for assemblies or default to omit -x.
            Writes alignments.paf (with cg by default) or alignments.sam. Supply matching reference k-mers.
            """;
    static final String REPEAT_HELP = """
            winnowmap repeats-original --reference REF.fa[.gz] --out NEW
              [--k 15|19 --distinct 0.9998 --threads N --meryl FILE --timeout-seconds N]
            Prints repetitive-kmers.txt with the stock reference k-mer and count in each row.
            Use k=15 with the read presets or k=19 with asm20. See docs/literature/winnowmap/ORIGINAL.md.
            """;
    private static final Set<String> ALIGN = Set.of("reference","query","repeats","preset","format","threads",
            "cigar","executable","timeout-seconds","out");
    private static final Set<String> REPEAT = Set.of("reference","k","distinct","threads","meryl","timeout-seconds","out");
    private static final Pattern DNA = Pattern.compile("[ACGT]+");
    private WinnowmapOriginal() { }
    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length==0 || Set.of("-h","--help").contains(args[0])) {
            out.print(ALIGN_HELP); out.print(REPEAT_HELP); out.print(WinnowmapSupport.HELP); return 0;
        }
        if (args[0].equals("support")) return WinnowmapSupport.run(args,out,err);
        boolean align = args[0].equals("align-original");
        if (!align && !args[0].equals("repeats-original")) {err.println("FAIL2. See winnowmap --help.");return 2;}
        if (Arrays.asList(args).contains("--help") || Arrays.asList(args).contains("-h")) {
            out.print(align ? ALIGN_HELP : REPEAT_HELP);return 0;
        }
        try {
            var o=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length), align ? ALIGN : REPEAT);
            return VariantScoreAnalysis.execute("winnowmap",args[0],o,out,err,(work,manifest,warnings)->{
                int threads=FollowupSupport.integer(o,"threads",1,1,256);
                int timeout=FollowupSupport.integer(o,"timeout-seconds",86400,1,604800);
                Path reference=input(o,"reference",manifest);
                manifest.put("threads",threads);
                if (align) align(o,work,manifest,warnings,reference,threads,timeout);
                else repeats(o,work,manifest,warnings,reference,threads,timeout);
            });
        } catch (IllegalArgumentException ex) {err.println("FAIL2. "+ex.getMessage()+". See winnowmap --help.");return 2;}
    }
    private static Path input(Map<String,String> o,String key,Map<String,Object> m) throws IOException {
        Path p=Path.of(FollowupSupport.required(o,key)).toAbsolutePath().normalize();
        if (!Files.isRegularFile(p)||!Files.isReadable(p)) throw new VariantScoreAnalysis.Unavailable("Restore --"+key+" "+p);
        m.put(key+"_sha256",FollowupSupport.hash(p));return p;
    }
    private static void repeats(Map<String,String> o,Path work,Map<String,Object> m,List<String> warnings,
                                Path ref,int threads,int timeout) throws Exception {
        int k=FollowupSupport.integer(o,"k",15,15,19);
        if (k!=15 && k!=19) throw new IOException("Use k=15 for reads or k=19 for asm20");
        double q=FollowupSupport.number(o,"distinct",0.9998);
        if (!Double.isFinite(q)||q<=0||q>=1) throw new IOException("--distinct must be strictly between zero and one");
        var targets=lengths(ref,false);m.put("reference_contigs",targets.size());
        String exe=FollowupSupport.executable(o.getOrDefault("meryl","meryl"));
        verify(exe,"meryl snapshot (v1.0)",work,timeout,m);
        Path db=work.resolve("merylDB"),log=work.getParent().resolve("upstream.log");
        invoke(List.of(exe,"count","k="+k,"threads="+threads,"output",db.toString(),ref.toString()),work,null,log,timeout);
        Path list=work.resolve("repetitive-kmers.txt");
        invoke(List.of(exe,"print","greater-than","distinct="+Double.toString(q),db.toString()),work,list,log,timeout);
        long count=repeatRows(list,k);
        m.put("k",k);m.put("distinct_fraction",q);m.put("repeat_rows",count);
        if(count==0) warnings.add("No reference k-mer count exceeded meryl's selected distinct-count threshold. The emitted empty list applies no repeat weighting.");
        FollowupSupport.removeTree(db);
    }
    private static void align(Map<String,String> o,Path work,Map<String,Object> m,List<String> warnings,
                              Path ref,int threads,int timeout) throws Exception {
        String preset=FollowupSupport.required(o,"preset"),format=o.getOrDefault("format","paf");
        if(!Set.of("map-pb","map-ont","asm20","default").contains(preset)) throw new IOException("Choose map-pb, map-ont, asm20 or default");
        if(!Set.of("paf","sam").contains(format)) throw new IOException("Choose --format paf or sam");
        boolean paf=format.equals("paf"),cigar=FollowupSupport.bool(o,"cigar",true);
        if(!paf && o.containsKey("cigar")) throw new IOException("--cigar controls PAF cg output and requires --format paf");
        Path query=input(o,"query",m),list=input(o,"repeats",m);
        int k=preset.equals("asm20")?19:15;
        long nr=repeatRows(list,k);
        if(nr==0) warnings.add("The supplied repeat list is empty. Winnowmap will perform alignment without downweighting any k-mers.");
        String exe=FollowupSupport.executable(o.getOrDefault("executable","winnowmap"));
        verify(exe,"2.03",work,timeout,m);
        var targets=lengths(ref,false);var queries=lengths(query,true);
        var cmd=new ArrayList<>(List.of(exe,"-W",list.toString()));
        if(!preset.equals("default")) cmd.addAll(List.of("-x",preset));
        if (!paf) cmd.add("-a");else if (cigar) cmd.add("-c");
        cmd.addAll(List.of("-t",Integer.toString(threads),ref.toString(),query.toString()));
        Path output=work.resolve("alignments."+format);
        invoke(cmd,work,output,work.getParent().resolve("upstream.log"),timeout);
        long mapped=0,records=0;
        if(paf) {
            try(var reader=Files.newBufferedReader(output)) {
                for(String line;(line=reader.readLine())!=null;) {
                    PafAlignments.parseWinnowmap(line,queries,targets,cigar);mapped++;records++;
                }
            }
        } else {
            try(var sam=SamReaderFactory.makeDefault().validationStringency(ValidationStringency.SILENT).open(output)) {
                var dict=sam.getFileHeader().getSequenceDictionary();
                if(dict.size()!=targets.size()) throw new IOException("SAM reference dictionary is incomplete; check reference size or use PAF");
                for(var sq:dict.getSequences()) if(!Long.valueOf(sq.getSequenceLength()).equals(targets.get(sq.getSequenceName())))
                    throw new IOException("Unexpected SAM reference length or name");
                long primary=0;
                for(var row:sam) {
                    if(!queries.containsKey(row.getReadName())) throw new IOException("SAM query name missing from input");
                    records++;if(!row.getReadUnmappedFlag())mapped++;
                    if(!row.isSecondaryOrSupplementary())primary++;
                }
                if(primary!=queries.size()) throw new IOException("SAM output does not contain one primary record per query");
            }
        }
        m.put("preset",preset);m.put("format",format);m.put("k",k);m.put("repeat_rows",nr);
        m.put("queries",queries.size());m.put("reference_contigs",targets.size());m.put("alignment_records",records);m.put("mapped_records",mapped);
        if(mapped==0) warnings.add("The genuine mapper completed with no mapped records. Check the query species, reference and preset.");
    }
    static long repeatRows(Path p,int k) throws IOException {
        long n=0;
        try(var r=Files.newBufferedReader(p)) {
            for(String s;(s=r.readLine())!=null;) {
                if(s.isBlank()) continue;
                String[] t=s.strip().split("\\s+");
                if(t.length!=2 || t[0].length()!=k || !DNA.matcher(t[0]).matches())
                    throw new IOException("Expected an uppercase "+k+"-base k-mer and an integer count on repeat-list row "+(n+1));
                try {if(Long.parseLong(t[1])<1)throw new NumberFormatException();}
                catch(NumberFormatException e){throw new IOException("Expected a positive repeat count on row "+(n+1),e);}
                n++;
            }
        }return n;
    }
    private static Map<String,Long> lengths(Path p,boolean allowReads) throws IOException {
        var out=new LinkedHashMap<String,Long>();
        try(var r=FollowupSupport.textReader(p)) {
            String first=r.readLine();
            if(first==null)throw new IOException("Empty sequence file "+p);
            if(allowReads && first.startsWith("@")) {
                try(var fastq=new FastqIO.Reader(p)) {
                    for(FastqIO.Read read;(read=fastq.next())!=null;) add(out,read.header().substring(1),read.sequence().length());
                }
            } else {
                if(!first.startsWith(">"))throw new IOException("Expected FASTA reference or a FASTA/FASTQ query: "+p);
                String name=first.substring(1);long size=0;
                for(String l;(l=r.readLine())!=null;) {
                    if(l.startsWith(">")) {add(out,name,size);name=l.substring(1);size=0;}
                    else {size=Math.addExact(size,l.strip().length());}
                }
                add(out,name,size);
            }
        }
        return out;
    }
    private static void add(Map<String,Long> m,String header,long size) throws IOException {
        String name=header.split("\\s+",2)[0];
        if(name.isEmpty() || size<=0 || m.putIfAbsent(name,size)!=null)
            throw new IOException("Sequence input requires nonempty sequences and unique first-token IDs: "+name);
    }
    private static void verify(String exe,String expected,Path work,int timeout,Map<String,Object> m) throws Exception {
        Path banner=work.resolve("version.txt");
        invoke(List.of(exe,"--version"),work,null,banner,Math.min(timeout,60));
        String version=Files.readString(banner).strip();
        if(!version.equals(expected))throw new VariantScoreAnalysis.Unavailable("Expected "+expected+" but "+exe+" reports "+version+". Select the pinned executables described in docs/literature/winnowmap/ORIGINAL.md");
        m.put("runtime",exe);m.put("runtime_version",version);Files.delete(banner);
    }
    static void invoke(List<String> cmd,Path cwd,Path stdout,Path log,int timeout) throws Exception {
        // A Windows append-only process handle silently discards Cygwin writes.
        // Give each child a fresh ordinary file, then append it in Java.
        Path diagnostics=Files.createTempFile(cwd,"process-",".log");
        var pb=new ProcessBuilder(cmd).directory(cwd.toFile());
        if(stdout==null)pb.redirectErrorStream(true).redirectOutput(diagnostics.toFile());
        else pb.redirectOutput(stdout.toFile()).redirectError(diagnostics.toFile());
        try {
            Process proc;
            try {proc=pb.start();}
            catch(IOException e){throw new VariantScoreAnalysis.Unavailable("Cannot start "+cmd.get(0)+". Set --executable or --meryl to the installed Winnowmap 2.03 release binary");}
            try {
                if(!proc.waitFor(timeout,TimeUnit.SECONDS))throw new IOException("Upstream process timed out. Inspect upstream.log or increase --timeout-seconds");
                if(proc.exitValue()!=0)throw new IOException("Upstream process returned exit "+proc.exitValue()+". Check input files and upstream.log");
            } finally {
                if(proc.isAlive()){proc.descendants().forEach(ProcessHandle::destroyForcibly);proc.destroyForcibly();proc.waitFor();}
            }
        } finally {
            try(var combined=Files.newOutputStream(log,StandardOpenOption.CREATE,StandardOpenOption.APPEND)){
                Files.copy(diagnostics,combined);
            } finally {Files.deleteIfExists(diagnostics);}
        }
    }
}
