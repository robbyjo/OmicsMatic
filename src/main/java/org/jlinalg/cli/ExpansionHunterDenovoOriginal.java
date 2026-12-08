/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.*;
import htsjdk.samtools.*;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;
import java.util.regex.Pattern;

/** Calls the distinct catalogue-free EHdn v0.9.0 profile and merge programs. */
final class ExpansionHunterDenovoOriginal {
    static final String HELP = """
        expansionhunter-denovo original-profile --reads SAMPLE.bam|cram --reference REF.fa --out NEW
          --min-unit-len 2 --max-unit-len 20 --min-anchor-mapq 50 --max-irr-mapq 40 --log-reads false
          Streams one sample without an alignment index. Use its alignment FASTA; index the FASTA for CRAM.
          Outputs original/sample.str_profile.json, sample.locus.tsv and sample.motif.tsv in original/.
          --log-reads true adds original/sample.reads.tsv, containing individual read identifiers.
        expansionhunter-denovo original-merge --manifest SAMPLES.tsv --reference INDEXED.fa --out NEW
          Three tab-separated fields: sample_id, status (case or control), path to individual STR profile.
          A header is optional; relative paths resolve beside the manifest. Outputs original/cohort.multisample_profile.json.
          The original merge accepts --min-unit-len and --max-unit-len but retains all observed motifs.
        Both: --executable /path/to/ExpansionHunterDenovo --timeout-seconds N
        """;
    private static final Set<String> COMMON=Set.of("out","reference","executable","timeout-seconds","min-unit-len","max-unit-len");
    private ExpansionHunterDenovoOriginal() {}
    static int run(String op,String[] args,PrintStream out,PrintStream err) {
        if(args.length==1&&args[0].equals("--help")){out.print(HELP);return 0;}
        try {
            Set<String> keys=new HashSet<>(COMMON);
            if(op.equals("original-profile"))keys.addAll(List.of("reads","log-reads","min-anchor-mapq","max-irr-mapq"));
            else if(op.equals("original-merge"))keys.add("manifest");
            else throw new IllegalArgumentException("Unknown original EHdn operation "+op);
            var options=FollowupSupport.options(args,keys);
            return VariantScoreAnalysis.execute("ExpansionHunter-Denovo",op,options,out,err,
                    (work,manifest,warnings)->analyze(op,options,work,manifest,warnings));
        } catch(IllegalArgumentException ex){err.println("FAIL2. "+ex.getMessage()+". See expansionhunter-denovo --help.");return 2;}
    }
    private static Path input(Map<String,String> o,String key) throws IOException {
        return file(Path.of(FollowupSupport.required(o,key)),"--"+key);
    }
    private static Path file(Path p,String label) throws IOException {
        p=p.toAbsolutePath().normalize();
        if(!Files.isRegularFile(p)||!Files.isReadable(p))throw new NoSuchFileException(label+" "+p);
        return p;
    }
    private static Path runtime(Map<String,String> o) throws IOException {
        List<Path> paths=new ArrayList<>();
        if(o.containsKey("executable"))paths.add(Path.of(o.get("executable")));
        else {
            paths.add(Path.of(System.getProperty("user.home"),".local","opt","omicsmatic","expansionhunter-denovo","0.9.0","bin","ExpansionHunterDenovo"));
            for(String dir:System.getenv().getOrDefault("PATH","").split(Pattern.quote(File.pathSeparator)))
                if(!dir.isBlank())paths.add(Path.of(dir,"ExpansionHunterDenovo"));
        }
        for(Path p:paths)if(Files.isExecutable(p)&&Files.isRegularFile(p))return p.toRealPath();
        throw new VariantScoreAnalysis.Unavailable("Install ExpansionHunterDenovo v0.9.0 and pass --executable /path/to/ExpansionHunterDenovo");
    }
    private static void process(List<String> cmd,Path cwd,Path log,long deadline) throws Exception {
        Process p;
        try {p=new ProcessBuilder(cmd).directory(cwd.toFile()).redirectErrorStream(true).redirectOutput(log.toFile()).start();}
        catch(IOException ex){throw new VariantScoreAnalysis.Unavailable("Cannot start ExpansionHunterDenovo. Select a compatible v0.9.0 executable using --executable");}
        try {
            if(!p.waitFor(Math.max(0,deadline-System.nanoTime()),TimeUnit.NANOSECONDS))throw new IOException("Original caller exceeded --timeout-seconds. Increase the limit or check the input size");
            if(p.exitValue()!=0)throw new IOException("Original caller exited "+p.exitValue()+". Inspect "+log.getFileName()+" for its diagnostic");
        } finally {if(p.isAlive()){p.descendants().forEach(ProcessHandle::destroyForcibly);p.destroyForcibly();p.waitFor();}}
    }
    private static void scanWarnings(Path log,List<String> warnings) throws IOException {
        long count;
        try(var lines=Files.lines(log)){count=lines.filter(l->l.startsWith("[W::")||l.contains("[warning]")||l.contains("[error]")||l.startsWith("[E::")).count();}
        if(count>0)warnings.add("WARNING. The original runtime emitted "+count+" warning/error messages. Inspect the retained local caller.log before interpreting read evidence.");
    }
    private static JsonObject object(Path p) throws IOException {
        try(var in=Files.newBufferedReader(p)){return JsonParser.parseReader(in).getAsJsonObject();}
        catch(JsonParseException|IllegalStateException e){throw new IOException("Expected a JSON object in "+p.getFileName(),e);}
    }
    private static long count(JsonElement e,String field) throws IOException {
        try {
            if(e==null||!e.isJsonPrimitive()||!e.getAsJsonPrimitive().isNumber())throw new ArithmeticException();
            long n=e.getAsBigDecimal().longValueExact();if(n<0)throw new ArithmeticException();
            return n;
        } catch(ArithmeticException|NumberFormatException ex){throw new IOException("Invalid nonnegative integer for "+field);}
    }
    record Profile(long length,double depth,long motifs,long anchors,long pairs,long regions) {}
    static Profile profile(Path json,boolean produced) throws IOException {
        JsonObject d=object(json);long length=count(d.get("ReadLength"),"ReadLength");
        if(length==0||!d.has("Depth")||!d.get("Depth").isJsonPrimitive()||!d.getAsJsonPrimitive("Depth").isNumber())throw new IOException("Expected positive ReadLength and numeric Depth in the individual STR profile");
        double depth=d.get("Depth").getAsDouble();
        if(!Double.isFinite(depth)||depth<=0)throw new IOException("Depth must be finite and positive for normalization");
        long motifs=0,anchors=0,pairs=0,regions=0;
        for(var e:d.entrySet()) {
            if(e.getKey().equals("ReadLength")||e.getKey().equals("Depth"))continue;
            var rec=e.getValue().getAsJsonObject();motifs++;long within=0;
            if(produced&&(!rec.has("RepeatUnit")||!rec.get("RepeatUnit").getAsString().equals(e.getKey())||!rec.has("IrrPairCount")||!rec.has("AnchoredIrrCount")))
                throw new IOException("Incomplete original motif record "+e.getKey());
            if(rec.has("RegionsWithIrrAnchors"))for(var r:rec.getAsJsonObject("RegionsWithIrrAnchors").entrySet()){within+=count(r.getValue(),"regional IRR count");regions++;}
            if(produced&&within!=count(rec.get("AnchoredIrrCount"),"AnchoredIrrCount"))throw new IOException("Original regional counts disagree with AnchoredIrrCount for "+e.getKey());
            anchors+=within;
            if(rec.has("IrrPairCount"))pairs+=count(rec.get("IrrPairCount"),"IrrPairCount");
        }
        return new Profile(length,depth,motifs,anchors,pairs,regions);
    }
    record Entry(String id,String status,Path path) {}
    static List<Entry> entries(Path manifest) throws IOException {
        List<Entry> rows=new ArrayList<>();Set<String> seen=new HashSet<>();
        try(var in=Files.newBufferedReader(manifest)) {
            boolean first=true;
            for(String line;(line=in.readLine())!=null;){
                if(line.isBlank()||line.startsWith("#"))continue;
                String[] f=line.split("\t",-1);
                if(first&&f.length==3&&(f[0].equals("sample_id")||f[0].equals("sample"))&&f[1].equals("status")){first=false;continue;}
                first=false;
                if(f.length!=3||f[0].isBlank()||f[0].chars().anyMatch(Character::isWhitespace)||!Set.of("case","control").contains(f[1])||f[2].isBlank())
                    throw new IOException("Manifest requires three tab-separated columns: sample_id, case|control, profile path; the original requires sample IDs without whitespace");
                if(!seen.add(f[0]))throw new IOException("Duplicate sample ID in the merge manifest: "+f[0]);
                rows.add(new Entry(f[0],f[1],file(manifest.toAbsolutePath().getParent().resolve(f[2]),"Sample profile")));
            }
        }
        if(rows.isEmpty())throw new IOException("The merge manifest has no samples");
        return rows;
    }
    private static void checkAlignment(Path p,Path ref,List<String>warnings,long deadline) throws IOException {
        String name=p.getFileName().toString().toLowerCase(Locale.ROOT);
        if(!name.endsWith(".bam")&&!name.endsWith(".cram"))throw new IOException("Provide a single-sample BAM or CRAM");
        if(name.endsWith(".cram"))indexed(ref);
        try(var sam=SamReaderFactory.makeDefault().referenceSequence(ref.toFile()).validationStringency(ValidationStringency.SILENT).open(p)) {
            Path fai=Path.of(ref+".fai");
            if(Files.isRegularFile(fai)) {
                var seqs=sam.getFileHeader().getSequenceDictionary();int matched=0;
                try(var rows=Files.newBufferedReader(fai)) {
                    for(String line;(line=rows.readLine())!=null;) {
                        String[] fields=line.split("\t",-1);if(fields.length<5)throw new IOException("Malformed FASTA index");
                        String label=fields[0];var seq=seqs.getSequence(label);
                        if(seq==null)seq=seqs.getSequence(label.startsWith("chr")?label.substring(3):"chr"+label);
                        if(seq!=null) {
                            if(seq.getSequenceLength()!=Long.parseLong(fields[1]))throw new IOException("Reference and alignment lengths disagree at "+label+". Use the original alignment assembly");
                            matched++;
                        }
                    }
                }
                if(matched==0)throw new IOException("The alignment and indexed FASTA have no shared contig names. Check the reference assembly");
            } else warnings.add("WARNING. BAM profiling streams the alignment. Supply a FASTA .fai from samtools faidx to check matching alignment and reference contigs.");
            var samples=new HashSet<String>();
            for(var group:sam.getFileHeader().getReadGroups())if(group.getSample()!=null&&!group.getSample().isBlank())samples.add(group.getSample());
            if(samples.size()>1)throw new IOException("The input alignment contains multiple samples; prepare one single-sample file per STR profile");
            if(samples.isEmpty())warnings.add("WARNING. Read groups do not identify a sample. Confirm the alignment contains a single individual.");
            try(var reads=sam.iterator()){
                while(reads.hasNext()){
                    if(System.nanoTime()>=deadline)throw new IOException("Alignment preflight exceeded --timeout-seconds");
                    var rec=reads.next();int tid=rec.getReferenceIndex();
                    if(!rec.isSecondaryOrSupplementary()&&tid>=0&&tid<=22&&rec.getReadLength()>0)return;
                }
            }
        }
        throw new IOException("No usable primary alignment on BAM dictionary indices 0 through 22. EHdn cannot estimate its depth. Check alignments and their original contig ordering");
    }
    private static void indexed(Path ref) throws IOException {
        if(!Files.isRegularFile(Path.of(ref+".fai"))||Files.size(Path.of(ref+".fai"))==0)
            throw new VariantScoreAnalysis.Unavailable("Create the adjacent FASTA index with samtools faidx "+ref);
    }
    private static long tableRows(Path file,String header) throws IOException {
        long n=0;int width=header.split("\t",-1).length;
        try(var lines=Files.newBufferedReader(file)){
            if(!header.equals(lines.readLine()))throw new IOException("Unexpected or missing original column header in "+file.getFileName());
            for(String l;(l=lines.readLine())!=null;){if(l.split("\t",-1).length!=width)throw new IOException("Incomplete original row in "+file.getFileName());n++;}
        }
        return n;
    }
    private static Path product(Path folder,String name) throws IOException {
        Path file=folder.resolve(name);
        if(!Files.isRegularFile(file)||Files.size(file)==0)throw new IOException("The original runtime omitted or emptied "+name+". Inspect caller.log");
        return file;
    }
    private static void runProfile(Map<String,String> o,Path ref,Path work,Path original,List<String> cmd,Map<String,Object> manifest,List<String>warnings,long deadline) throws Exception {
        Path bam=input(o,"reads");checkAlignment(bam,ref,warnings,deadline);
        int anchor=FollowupSupport.integer(o,"min-anchor-mapq",50,0,255),irr=FollowupSupport.integer(o,"max-irr-mapq",40,0,255);
        boolean readLog=FollowupSupport.bool(o,"log-reads",false);
        cmd.addAll(List.of("--reads",bam.toString(),"--min-anchor-mapq",""+anchor,"--max-irr-mapq",""+irr,"--output-prefix",original.resolve("sample").toString()));
        if(readLog)cmd.add("--log-reads");
        Path log=work.getParent().resolve("caller.log");manifest.put("execution_argv",cmd);process(cmd,work,log,deadline);scanWarnings(log,warnings);
        Profile result=profile(product(original,"sample.str_profile.json"),true);
        long loci=tableRows(product(original,"sample.locus.tsv"),"contig\tstart\tend\tmotif\tnum_anc_irrs\tnorm_num_anc_irrs\thet_str_size");
        long motifs=tableRows(product(original,"sample.motif.tsv"),"motif\tnum_paired_irrs\tnorm_num_paired_irrs");
        long readRows=readLog?tableRows(product(original,"sample.reads.tsv"),"pair_type\tmotif\tread_type\tread_pos\tmate_type\tmate_pos\tname"):-1;
        try(var out=VariantScoreAnalysis.output(work,"summary.tsv","read_length","depth","profile_motifs","anchored_irrs","irr_pairs","locus_rows","motif_rows","read_log_rows")){
            out.printRecord(result.length(),result.depth(),result.motifs(),result.anchors(),result.pairs(),loci,motifs,readRows<0?"":readRows);
        }
        if(result.anchors()==0||result.pairs()==0)warnings.add("WARNING. The original profile reports "+result.anchors()+" anchored in-repeat reads and "+result.pairs()+" paired in-repeat reads. Inspect library coverage, mate representation and mapping-quality settings. A zero channel does not establish absence of a repeat.");
        if(result.depth()<1)warnings.add("WARNING. Estimated depth is below 1x. The caller divides contig-wide read bases by full contig lengths; sparse regional inputs can produce extreme depth-normalized counts. Use whole-genome alignments for genome-wide discovery.");
        if(result.length()<100||result.length()>200)warnings.add("WARNING. Mean read length is outside the original tool's documented 100–200 bp short-read application. Compare libraries with similar read and fragment lengths.");
        if(irr>=anchor)warnings.add("WARNING. In-repeat and anchor MAPQ ranges overlap. The original classifier tests in-repeat evidence first. Interpret this sensitivity against the default MAPQ thresholds of 40 and 50.");
    }
    private static void runMerge(Map<String,String> o,Path ref,Path work,Path original,List<String> cmd,Map<String,Object> manifest,List<String>warnings,long deadline) throws Exception {
        indexed(ref);List<Entry> rows=entries(input(o,"manifest"));Path stage=Files.createDirectory(work.resolve("stage"));Path aliases=Files.createDirectory(stage.resolve("profiles"));
        Path normalized=stage.resolve("manifest.tsv");var expected=new LinkedHashMap<String,Profile>();
        try(var t=Files.newBufferedWriter(normalized);var inputs=VariantScoreAnalysis.output(work,"samples.tsv","sample_id","status","profile_path")){
            for(Entry e:rows){
                if(System.nanoTime()>=deadline)throw new IOException("Merge input validation exceeded --timeout-seconds");
                expected.put(e.id(),profile(e.path(),false));
                String name=expected.size()+".json";Path alias=aliases.resolve(name);
                try{Files.createSymbolicLink(alias,e.path());}catch(UnsupportedOperationException|IOException ex){Files.copy(e.path(),alias);}
                t.write(e.id()+"\t"+e.status()+"\tprofiles/"+name+"\n");inputs.printRecord(e.id(),e.status(),e.path());
            }
        }
        cmd.addAll(List.of("--manifest","manifest.tsv","--output-prefix",original.resolve("cohort").toString()));
        Path log=work.getParent().resolve("caller.log");manifest.put("execution_argv",cmd);process(cmd,stage,log,deadline);scanWarnings(log,warnings);
        JsonObject merged=object(product(original,"cohort.multisample_profile.json")),param=merged.getAsJsonObject("Parameters");
        var lengths=param.getAsJsonObject("ReadLengths");var depths=param.getAsJsonObject("Depths");
        if(!lengths.keySet().equals(expected.keySet())||!depths.keySet().equals(expected.keySet()))throw new IOException("Merged sample names differ from the input manifest");
        var anchors=new HashMap<String,Long>();var pairs=new HashMap<String,Long>();long regions=0,motifs=0;
        if(!merged.has("Counts"))throw new IOException("Missing Counts in original merge");
        if(!merged.get("Counts").isJsonNull())for(var e:merged.getAsJsonObject("Counts").entrySet()){
            motifs++;var rec=e.getValue().getAsJsonObject();
            if(rec.has("IrrPairCounts"))accumulate(rec.getAsJsonObject("IrrPairCounts"),pairs,expected.keySet());
            if(rec.has("RegionsWithIrrAnchors"))for(var region:rec.getAsJsonObject("RegionsWithIrrAnchors").entrySet()){
                regions++;accumulate(region.getValue().getAsJsonObject(),anchors,expected.keySet());
            }
        }
        try(var out=VariantScoreAnalysis.output(work,"summary.tsv","sample_id","read_length","depth","anchored_irrs","irr_pairs")){
            for(var e:expected.entrySet()){
                String id=e.getKey();Profile p=e.getValue();long a=anchors.getOrDefault(id,0L),i=pairs.getOrDefault(id,0L);
                if(count(lengths.get(id),"ReadLength")!=p.length()||depths.get(id).getAsDouble()!=p.depth()||p.anchors()!=a||p.pairs()!=i)
                    throw new IOException("Original merge changed sample parameters or the summed region/pair counts for "+id);
                out.printRecord(id,p.length(),p.depth(),a,i);
            }
        }
        manifest.put("original_merged_motifs",motifs);manifest.put("original_merged_regions",regions);
        if(o.containsKey("min-unit-len")||o.containsKey("max-unit-len"))warnings.add("WARNING. The v0.9.0 merge accepts motif-length options but does not apply them. Set the desired range when profiling reads or filter the merged result explicitly.");
        if(motifs==0||regions==0)warnings.add("WARNING. The original merge contains "+motifs+" motifs with evidence and "+regions+" anchored regions. Inspect the per-sample counts before downstream comparisons.");
        FollowupSupport.removeTree(stage);
    }
    private static void accumulate(JsonObject values,Map<String,Long> sums,Set<String> ids) throws IOException {
        for(var e:values.entrySet()){
            if(!ids.contains(e.getKey()))throw new IOException("Merged counts contain an unknown sample ID");
            sums.merge(e.getKey(),count(e.getValue(),"merged count"),Math::addExact);
        }
    }
    private static void analyze(String op,Map<String,String> o,Path work,Map<String,Object> manifest,List<String>warnings) throws Exception {
        Path exe=runtime(o);int seconds=FollowupSupport.integer(o,"timeout-seconds",86400,1,Integer.MAX_VALUE);
        long deadline=System.nanoTime()+TimeUnit.SECONDS.toNanos(seconds);
        Path version=work.getParent().resolve("version.log");process(List.of(exe.toString(),"--version"),work,version,deadline);
        if(!Files.readString(version).strip().equals("ExpansionHunter Denovo v0.9.0"))throw new VariantScoreAnalysis.Unavailable("Select the original ExpansionHunterDenovo v0.9.0 binary with --executable");
        Path ref=input(o,"reference"),original=Files.createDirectory(work.resolve("original"));
        int min=FollowupSupport.integer(o,"min-unit-len",2,1,Integer.MAX_VALUE),max=FollowupSupport.integer(o,"max-unit-len",20,min,Integer.MAX_VALUE);
        if(max<min)throw new IllegalArgumentException("--max-unit-len must be at least --min-unit-len");
        boolean profiling=op.equals("original-profile");
        var cmd=new ArrayList<>(List.of(exe.toString(),profiling?"profile":"merge","--reference",ref.toString(),"--min-unit-len",""+min,"--max-unit-len",""+max));
        manifest.put("runtime_version","0.9.0");
        if(profiling)runProfile(o,ref,work,original,cmd,manifest,warnings,deadline);
        else runMerge(o,ref,work,original,cmd,manifest,warnings,deadline);
    }
}
