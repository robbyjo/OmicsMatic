/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.*;
import htsjdk.samtools.*;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;
import java.util.regex.Pattern;

/** The original single-sample ExpansionHunter v5.0.0 graph-based genotyper. */
final class ExpansionHunterOriginal {
    static final String HELP = """
        expansionhunter original-genotype --reads SAMPLE.bam|cram --reference REF.fa --catalog LOCI.json --out NEW
          --analysis-mode seeking|streaming (default seeking) --sex female|male (default female)
          --aligner dag-aligner|path-aligner --threads N --region-extension-length BP --log-level LEVEL
          --executable /path/to/ExpansionHunter --timeout-seconds N
          Use the alignment assembly and indexed FASTA. The catalog uses 0-based half-open coordinates.
          Seeking needs an indexed coordinate-sorted alignment. Streaming also accepts unindexed alignments.
          Output includes original/genotypes.json, original/genotypes.vcf, original/genotypes_realigned.bam
          and summary.tsv with the caller's unaltered genotype and VCF filter for each variant.
        """;
    private static final Set<String> OPTIONS = Set.of("reads","reference","catalog","analysis-mode","sex",
            "threads","aligner","region-extension-length","log-level","executable","timeout-seconds","out");
    private ExpansionHunterOriginal() {}

    static int run(String op, String[] args, PrintStream out, PrintStream err) {
        if (args.length == 1 && args[0].equals("--help")) {out.print(HELP);return 0;}
        try {
            if (!op.equals("original-genotype")) throw new IllegalArgumentException("Unknown ExpansionHunter operation " + op);
            var options = FollowupSupport.options(args, OPTIONS);
            return VariantScoreAnalysis.execute("ExpansionHunter",op,options,out,err,
                    (work,manifest,warnings)->analyze(options,work,manifest,warnings));
        } catch (IllegalArgumentException e) {err.println("FAIL2. " + e.getMessage() + ". See expansionhunter --help.");return 2;}
    }
    private static Path executable(Map<String,String> options) throws IOException {
        var paths = new ArrayList<Path>();
        if (options.containsKey("executable")) paths.add(Path.of(options.get("executable")));
        else {
            paths.add(Path.of(System.getProperty("user.home"),".local","opt","omicsmatic","expansionhunter","5.0.0","bin","ExpansionHunter"));
            for (String dir : System.getenv().getOrDefault("PATH","").split(Pattern.quote(File.pathSeparator)))
                if (!dir.isBlank()) paths.add(Path.of(dir,"ExpansionHunter"));
        }
        for (Path p : paths) if (Files.isRegularFile(p) && Files.isExecutable(p)) return p.toRealPath();
        throw new VariantScoreAnalysis.Unavailable("Install the ExpansionHunter v5.0.0 release and pass --executable /path/to/ExpansionHunter");
    }
    private static Path input(Map<String,String> options, String key) throws IOException {
        Path p = Path.of(FollowupSupport.required(options,key)).toAbsolutePath().normalize();
        if (!Files.isRegularFile(p) || !Files.isReadable(p)) throw new NoSuchFileException("--"+key+" "+p);
        return p;
    }
    private static String choice(Map<String,String> options, String key, String def, String... allowed) {
        String value = options.getOrDefault(key,def);
        if (!Arrays.asList(allowed).contains(value)) throw new IllegalArgumentException("--"+key+" expects "+String.join(" or ",allowed));
        return value;
    }
    private static void process(List<String> args, Path log, long deadline) throws Exception {
        Process p;
        try {p = new ProcessBuilder(args).redirectErrorStream(true).redirectOutput(log.toFile()).start();}
        catch(IOException e) {throw new VariantScoreAnalysis.Unavailable("Cannot start the selected ExpansionHunter runtime ("+e.getMessage()+"). Install a compatible v5.0.0 binary and select --executable");}
        try {
            if (!p.waitFor(Math.max(0,deadline-System.nanoTime()),TimeUnit.NANOSECONDS))
                throw new IOException("ExpansionHunter exceeded --timeout-seconds. Increase the limit or use a smaller validated catalog");
            if (p.exitValue()!=0) {
                boolean contigError=false;
                try (var rows=Files.newBufferedReader(log)) {
                    for(String line;(line=rows.readLine())!=null;)
                        if(line.contains("Invalid contig name")||line.contains("Unknown contig"))contigError=true;
                }
                throw new IOException("ExpansionHunter exit "+p.exitValue()+". "+
                        (contigError?"Check the catalog contig names against both the reads and the reference. ":"")+
                        "Read "+log.getFileName()+" for the original diagnostic");
            }
        } finally {
            if (p.isAlive()) {p.descendants().forEach(ProcessHandle::destroyForcibly);p.destroyForcibly();p.waitFor();}
        }
    }
    static Set<String> catalog(Path path) throws IOException {
        var ids = new LinkedHashSet<String>();
        try(var in=Files.newBufferedReader(path)) {
            for (JsonElement record : JsonParser.parseReader(in).getAsJsonArray()) {
                JsonObject locus=record.getAsJsonObject();
                String id=locus.get("LocusId").getAsString();
                if(id.isBlank() || !ids.add(id)) throw new IOException("Empty or duplicate LocusId in --catalog: "+id);
                for(String field:List.of("LocusStructure","ReferenceRegion","VariantType"))
                    if(!locus.has(field))throw new IOException("Catalog locus "+id+" is missing "+field);
            }
        } catch (RuntimeException e) {throw new IOException("Malformed ExpansionHunter catalog; supply a JSON array with LocusId, LocusStructure, ReferenceRegion and VariantType",e);}
        if(ids.isEmpty())throw new IOException("The variant catalog contains zero loci");
        return ids;
    }
    static void requireSeekingIndex(Path reads) throws IOException {
        String suffix=reads.getFileName().toString().toLowerCase(Locale.ROOT).endsWith(".cram")?".crai":".bai";
        if(!Files.isRegularFile(Path.of(reads+suffix))&&!Files.isRegularFile(Path.of(reads+".csi")))
            throw new VariantScoreAnalysis.Unavailable("Create the adjacent index "+reads.getFileName()+suffix+
                    " with samtools index, or use --analysis-mode streaming. ExpansionHunter v5.0.0 appends the index suffix to the complete alignment filename");
    }
    private static void alignment(Path reads,Path ref,String mode,List<String> warnings) throws IOException {
        String file=reads.getFileName().toString(), low=file.toLowerCase(Locale.ROOT);
        if (!low.endsWith(".bam") && !low.endsWith(".cram")) throw new IOException("Supply aligned reads as BAM or CRAM");
        if (mode.equals("seeking")) requireSeekingIndex(reads);
        try (var sam=SamReaderFactory.makeDefault().validationStringency(ValidationStringency.SILENT).referenceSequence(ref.toFile()).open(reads)) {
            var header=sam.getFileHeader();
            if(header.getSequenceDictionary().isEmpty())throw new IOException("Input alignment has no sequence dictionary");
            if(mode.equals("seeking") && header.getSortOrder()!=SAMFileHeader.SortOrder.coordinate)
                warnings.add("WARNING. The alignment header does not declare coordinate sorting. Seeking uses its index. Verify that samtools index succeeds on this file or use streaming mode.");
            var samples=new HashSet<String>();
            for(var g:header.getReadGroups())if(g.getSample()!=null&&!g.getSample().isBlank())samples.add(g.getSample());
            if(samples.size()>1) throw new IOException("Input contains multiple read-group samples. Supply one separately prepared alignment per sample");
        }
    }
    record VcfResult(String sample, Map<String,ArrayDeque<String>> filters) {}
    static VcfResult vcf(Path path) throws IOException {
        var filters = new LinkedHashMap<String,ArrayDeque<String>>();String sample=null;
        try(var lines=Files.newBufferedReader(path)) {
            for(String line;(line=lines.readLine())!=null;) {
                if(line.startsWith("##"))continue;
                String[] cols=line.split("\t",-1);
                if(line.startsWith("#CHROM\t")) {
                    if(cols.length!=10||cols[9].isBlank()||sample!=null)throw new IOException("Expected exactly one original VCF sample");
                    sample=cols[9];continue;
                }
                if(cols.length!=10||sample==null||cols[6].isBlank())throw new IOException("Malformed original VCF genotype record");
                var id=Arrays.stream(cols[7].split(";")).filter(s->s.startsWith("VARID=")).findFirst().orElseThrow(()->new IOException("Original VCF record missing VARID")).substring(6);
                filters.computeIfAbsent(id,k->new ArrayDeque<>()).add(cols[6]);
            }
        }
        if(sample==null)throw new IOException("Missing original VCF header");
        return new VcfResult(sample,filters);
    }
    private static String value(JsonObject o,String key) {return o.has(key)?o.get(key).getAsString():"";}
    static void callerWarnings(Path log,List<String> warnings) throws IOException {
        long mates=0,unpaired=0,unsummarized=0,hts=0;
        try(var in=Files.newBufferedReader(log)) {
            for(String line;(line=in.readLine())!=null;) {
                if(line.contains(",[Could not recover the mate of "))mates++;
                else if(line.contains(",[Skipping ")&&line.endsWith(" because it is unpaired]"))unpaired++;
                else if(line.contains(",[Cannot summarize ")&&line.contains(" for STR on node "))unsummarized++;
                else if(line.startsWith("[W::"))hts++;
            }
        }
        if(mates+unpaired+unsummarized+hts>0)
            warnings.add("WARNING. ExpansionHunter reported "+mates+" missing-mate, "+unpaired+" unpaired-read, "+
                    unsummarized+" unsummarized STR alignment and "+hts+" HTSlib warnings. See caller.log for the original messages. "+
                    "Regional BAMs can omit distant mates. Use the complete alignment when validating evidence at affected loci.");
    }
    static void summarize(Path folder,Path work,Set<String> catalog,List<String>warnings) throws IOException {
        JsonObject data;
        try(var in=Files.newBufferedReader(folder.resolve("genotypes.json"))) {data=JsonParser.parseReader(in).getAsJsonObject();}
        VcfResult vcf=vcf(folder.resolve("genotypes.vcf"));
        String sample=data.getAsJsonObject("SampleParameters").get("SampleId").getAsString();
        if(!vcf.sample().equals(sample))throw new IOException("Original JSON and VCF sample identifiers disagree");
        var loci=data.getAsJsonObject("LocusResults");
        if(loci==null||!loci.keySet().equals(catalog))throw new IOException("Original output does not cover the input catalog locus IDs");
        long missing=0,filtered=0,absent=0;
        try(var out=VariantScoreAnalysis.output(work,"summary.tsv","sample","locus_id","variant_id","type","region","allele_count","coverage","genotype","repeat_ci","vcf_filter")) {
            for(var e:loci.entrySet()) {
                var locus=e.getValue().getAsJsonObject();
                var vars=locus.getAsJsonObject("Variants");
                if(vars==null||vars.size()==0){absent++;continue;}
                for(var v:vars.entrySet()) {
                    var variant=v.getValue().getAsJsonObject();String id=v.getKey();
                    var flags=vcf.filters().get(id);
                    if(flags==null||flags.isEmpty()||!id.equals(value(variant,"VariantId")))throw new IOException("JSON/VCF variant identity mismatch at "+id);
                    String filter=flags.removeFirst(),gt=value(variant,"Genotype");
                    if(gt.isBlank()||gt.contains("."))missing++;
                    if(!filter.equals("PASS")&&!filter.equals("."))filtered++;
                    out.printRecord(sample,e.getKey(),id,value(variant,"VariantType"),value(variant,"ReferenceRegion"),value(locus,"AlleleCount"),value(locus,"Coverage"),gt,value(variant,"GenotypeConfidenceInterval"),filter);
                }
            }
        }
        if(vcf.filters().values().stream().anyMatch(q->!q.isEmpty()))throw new IOException("Original VCF contains variant records absent from JSON");
        if(missing>0||filtered>0||absent>0)warnings.add("WARNING. Original output has "+missing+" uncalled genotypes, "+filtered+" filtered VCF records and "+absent+" loci without variant records. Check coverage, reference and catalog coordinates before using these results.");
    }
    private static void analyze(Map<String,String> o,Path work,Map<String,Object> manifest,List<String>warnings) throws Exception {
        Path exe=executable(o);
        int timeout=FollowupSupport.integer(o,"timeout-seconds",86400,1,Integer.MAX_VALUE);
        long deadline=System.nanoTime()+TimeUnit.SECONDS.toNanos(timeout);
        Path version=work.getParent().resolve("version.log");process(List.of(exe.toString(),"--version"),version,deadline);
        if(!Pattern.compile("(?m)\\bExpansionHunter v5\\.0\\.0(?=[]\\s]|$)").matcher(Files.readString(version)).find())
            throw new VariantScoreAnalysis.Unavailable("Select the published ExpansionHunter v5.0.0 executable with --executable");
        Path reads=input(o,"reads"),ref=input(o,"reference"),variants=input(o,"catalog");
        if(!Files.isRegularFile(Path.of(ref+".fai")))throw new VariantScoreAnalysis.Unavailable("Index --reference with samtools faidx "+ref);
        var ids=catalog(variants);
        String mode=choice(o,"analysis-mode","seeking","seeking","streaming");
        String sex=choice(o,"sex","female","female","male");
        String aligner=choice(o,"aligner","dag-aligner","dag-aligner","path-aligner");
        String logLevel=choice(o,"log-level","info","trace","debug","info","warn","error");
        int threads=FollowupSupport.integer(o,"threads",1,1,Integer.MAX_VALUE);
        int extension=FollowupSupport.integer(o,"region-extension-length",1000,1,Integer.MAX_VALUE);
        alignment(reads,ref,mode,warnings);
        Path original=Files.createDirectory(work.resolve("original"));String stem=original.resolve("genotypes").toString();
        var cmd=List.of(exe.toString(),"--reads",reads.toString(),"--reference",ref.toString(),"--variant-catalog",variants.toString(),
                "--output-prefix",stem,"--analysis-mode",mode,"--sex",sex,"--aligner",aligner,"--threads",""+threads,
                "--region-extension-length",""+extension,"--log-level",logLevel);
        manifest.put("caller_version","5.0.0");manifest.put("catalog_loci",ids.size());manifest.put("execution_argv",cmd);
        Path log=work.getParent().resolve("caller.log");
        process(cmd,log,deadline);
        callerWarnings(log,warnings);
        for(String name:List.of("genotypes.json","genotypes.vcf","genotypes_realigned.bam"))
            if(!Files.isRegularFile(original.resolve(name))||Files.size(original.resolve(name))==0)throw new IOException("Original runtime omitted "+name);
        summarize(original,work,ids,warnings);
        try(var bam=SamReaderFactory.makeDefault().validationStringency(ValidationStringency.SILENT).open(original.resolve("genotypes_realigned.bam"))) {
            if(bam.getFileHeader().getSequenceDictionary().isEmpty())throw new IOException("Original realigned BAM is missing its sequence dictionary");
        }
        if(!o.containsKey("sex"))warnings.add("WARNING. The original default is female. Supply --sex male or female for the sample when evaluating sex-chromosome loci.");
    }
}
