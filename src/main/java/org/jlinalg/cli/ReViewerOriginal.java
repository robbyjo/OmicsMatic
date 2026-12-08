/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.*;
import htsjdk.samtools.*;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;
import java.util.regex.*;
import javax.xml.stream.*;

/** Runs Illumina REViewer 0.2.7 on ExpansionHunter graph alignments. */
final class ReViewerOriginal {
    static final String HELP = """
        reviewer original --reads sorted-graph.bam --vcf individual.vcf[.gz] --reference indexed.fa
          --catalog loci.json --locus ID[,ID...] --out NEW
          --region-extension-length 1000 --executable /path/to/REViewer --timeout-seconds 3600
          Use the same ExpansionHunter catalog, genome, and flanking extension that generated the graph BAM.
          A coordinate-sorted, indexed ExpansionHunter BAMlet with XG tags and single-sample VCF are required.
          Original figures and tables: original/plot.<locus>.svg, original/plot.metrics.tsv, original/plot.phasing.tsv.
        """;
    private static final Set<String> KEYS=Set.of("reads","vcf","reference","catalog","locus","out","region-extension-length","executable","timeout-seconds");
    private static final Pattern LOAD=Pattern.compile("Loading specification of locus (.+)$");
    private static final Pattern SIZE=Pattern.compile("Fragment length is estimated to be ([0-9]+)");
    private static final Pattern ORPHANS=Pattern.compile("Found ([0-9]+) unpaired reads");
    private ReViewerOriginal() {}

    static int run(String op,String[] args,PrintStream out,PrintStream err) {
        if(args.length==1&&args[0].equals("--help")){out.print(HELP);return 0;}
        try {
            if(!op.equals("original"))throw new IllegalArgumentException("Use reviewer original");
            var options=FollowupSupport.options(args,KEYS);
            return VariantScoreAnalysis.execute("REViewer",op,options,out,err,(work,manifest,warnings)->analyze(options,work,manifest,warnings));
        } catch(IllegalArgumentException ex){err.println("FAIL2. "+ex.getMessage()+". See reviewer original --help.");return 2;}
    }
    private static Path required(Map<String,String> o,String key) throws IOException {
        Path p=Path.of(FollowupSupport.required(o,key)).toAbsolutePath().normalize();
        if(!Files.isRegularFile(p)||!Files.isReadable(p))throw new NoSuchFileException("--"+key+" "+p);
        return p;
    }
    static List<String> requested(String text) throws IOException {
        var ids=new LinkedHashSet<String>();
        for(String id:text.split(",",-1)){
            if(id.isBlank()||id.contains("/")||id.contains("\\")||id.chars().anyMatch(Character::isISOControl)||!ids.add(id))
                throw new IOException("Requested locus IDs must be unique, nonempty names without path separators");
        }
        return new ArrayList<>(ids);
    }
    private static List<String> strings(JsonElement value) {
        if(value==null)throw new IllegalArgumentException("Missing field in ExpansionHunter locus catalog");
        if(!value.isJsonArray())return List.of(value.getAsString());
        var out=new ArrayList<String>();for(var e:value.getAsJsonArray())out.add(e.getAsString());return out;
    }
    static Map<String,String> variants(Path catalog,List<String> ids) throws IOException {
        Map<String,String> byVariant=new LinkedHashMap<>();Set<String> found=new HashSet<>();
        try(var f=FollowupSupport.textReader(catalog)){
            for(var item:JsonParser.parseReader(f).getAsJsonArray()){
                var e=item.getAsJsonObject();String id=e.get("LocusId").getAsString();
                if(!ids.contains(id))continue;
                if(!found.add(id))throw new IOException("Duplicate catalog locus "+id);
                var regions=strings(e.get("ReferenceRegion"));var types=strings(e.get("VariantType"));
                var names=e.has("VariantId")?strings(e.get("VariantId")):regions.size()==1?List.of(id):regions.stream().map(x->id+"_"+x).toList();
                if(regions.isEmpty()||names.size()!=regions.size()||types.size()!=regions.size())throw new IOException("Inconsistent variant, type and region lists for "+id);
                for(int i=0;i<names.size();i++){
                    if(!Set.of("Repeat","RareRepeat").contains(types.get(i)))throw new IOException("REViewer 0.2.7 supports repeat-only loci for plotting. Select a Repeat or RareRepeat locus instead of "+id);
                    if(byVariant.putIfAbsent(names.get(i),id)!=null)throw new IOException("Duplicate requested variant ID "+names.get(i));
                }
            }
        }
        if(found.size()!=ids.size()){
            var absent=new ArrayList<>(ids);absent.removeAll(found);throw new IOException("Requested locus missing from ExpansionHunter catalog: "+String.join(",",absent));
        }
        return byVariant;
    }
    record Calls(Map<String,int[]> copies,int adapted) {}
    static Calls stageVcf(Path input,Path output,Set<String> variants) throws IOException {
        Map<String,int[]> copies=new LinkedHashMap<>();boolean header=false;int adapted=0;
        try(var in=FollowupSupport.textReader(input);var out=Files.newBufferedWriter(output)){
            for(String line;(line=in.readLine())!=null;){
                if(line.startsWith("##")){out.write(line);out.newLine();continue;}
                if(line.startsWith("#CHROM\t")){
                    if(line.split("\t",-1).length!=10)throw new IOException("Use an ExpansionHunter VCF containing exactly one sample; subset the matching individual first");
                    header=true;out.write(line);out.newLine();continue;
                }
                if(line.isBlank()||line.startsWith("#"))continue;
                if(!header)throw new IOException("Missing single-sample VCF #CHROM header");
                String[] a=line.split("\t",-1);if(a.length!=10)throw new IOException("Malformed single-sample VCF record");
                String id=null;
                for(String t:a[7].split(";"))if(t.startsWith("VARID="))id=t.substring(6);
                if(id==null||!variants.contains(id))continue;
                if(copies.containsKey(id))throw new IOException("Multiple VCF records for requested VARID "+id);
                String[] format=a[8].split(":",-1),values=a[9].split(":",-1);
                int index=Arrays.asList(format).indexOf("REPCN");
                if(index<0||index>=values.length||values.length!=format.length||format.length<3)throw new IOException("Provide the original complete ExpansionHunter FORMAT/REPCN call for "+id);
                if(!values[index].matches("[0-9]+(/[0-9]+)?"))throw new IOException("Missing or unsupported REPCN for "+id+". Supply a called haploid or slash-delimited diploid repeat genotype");
                copies.put(id,Arrays.stream(values[index].split("/")).mapToInt(Integer::parseInt).toArray());
                boolean changed=false;
                if(index!=2){Collections.swap(Arrays.asList(format),index,2);Collections.swap(Arrays.asList(values),index,2);a[8]=String.join(":",format);a[9]=String.join(":",values);changed=true;}
                if(!a[7].contains("VARID="+id+";")){a[7]+=";";changed=true;}
                if(changed)adapted++;
                out.write(String.join("\t",a));out.newLine();
            }
        }
        if(!header)throw new IOException("Missing single-sample VCF header");
        for(String id:variants)if(!copies.containsKey(id))throw new IOException("No ExpansionHunter VCF record for VARID="+id+". Supply the matching caller VCF and catalog");
        return new Calls(copies,adapted);
    }
    static Path bamIndex(Path reads) throws IOException {
        String s=reads.toString();if(!s.toLowerCase(Locale.ROOT).endsWith(".bam"))throw new IOException("Supply the ExpansionHunter graph BAMlet produced by the caller");
        String stem=s.substring(0,s.length()-4);
        for(String c:List.of(s+".bai",stem+".bai",s+".csi",stem+".csi")){
            Path p=Path.of(c);if(Files.isRegularFile(p)&&Files.size(p)>0)return p;
        }
        throw new VariantScoreAnalysis.Unavailable("Coordinate-sort the ExpansionHunter graph BAMlet with samtools sort, then run samtools index on the sorted BAM");
    }
    private static Path runtime(Map<String,String> o) throws IOException {
        List<Path> candidates=new ArrayList<>();
        if(o.containsKey("executable"))candidates.add(Path.of(o.get("executable")));
        else {
            candidates.add(Path.of(System.getProperty("user.home"),".local","opt","omicsmatic","reviewer","0.2.7","bin","REViewer"));
            for(String dir:System.getenv().getOrDefault("PATH","").split(Pattern.quote(File.pathSeparator)))if(!dir.isBlank())candidates.add(Path.of(dir,"REViewer"));
        }
        for(Path path:candidates)if(Files.isRegularFile(path)&&Files.isExecutable(path))return path.toRealPath();
        throw new VariantScoreAnalysis.Unavailable("Install the Illumina REViewer v0.2.7 executable and pass --executable /path/to/REViewer");
    }
    private static int execute(List<String> argv,Path log,long deadline) throws Exception {
        Process p;
        try{p=new ProcessBuilder(argv).directory(log.getParent().toFile()).redirectErrorStream(true).redirectOutput(log.toFile()).start();}
        catch(IOException e){throw new VariantScoreAnalysis.Unavailable("Cannot execute the selected REViewer. Select a compatible v0.2.7 binary via --executable");}
        try {
            if(!p.waitFor(Math.max(0,deadline-System.nanoTime()),TimeUnit.NANOSECONDS))throw new IOException("REViewer exceeded --timeout-seconds. Increase the limit or analyze fewer loci. See caller.log");
            return p.exitValue();
        } finally {if(p.isAlive()){p.descendants().forEach(ProcessHandle::destroyForcibly);p.destroyForcibly();p.waitFor();}}
    }
    record Messages(Map<String,Integer> fragments,long unpaired,long inconsistent,long warnings,String error) {}
    static Messages messages(Path log) throws IOException {
        Map<String,Integer> lengths=new LinkedHashMap<>();String locus="",error=null;long unpaired=0,inconsistent=0,warnings=0;
        try(var in=Files.newBufferedReader(log)){
            for(String line;(line=in.readLine())!=null;){
                Matcher m=LOAD.matcher(line);if(m.find())locus=m.group(1);
                m=SIZE.matcher(line);if(m.find())lengths.put(locus,Integer.parseInt(m.group(1)));
                m=ORPHANS.matcher(line);if(m.find())unpaired+=Long.parseLong(m.group(1));
                if(line.contains("Encountered inconsistent alignment"))inconsistent++;
                if(line.contains("[warning]")||line.startsWith("[W::"))warnings++;
                if(line.contains("[error]")||line.startsWith("[E::")){
                    if(line.contains("flanking read fragments"))error="The original caller could not estimate fragment length. Check flanking pairs and the original region extension";
                    else if(line.contains("no read alignments"))error="No usable graph read pairs cover the target. Check XG locus tags, index and input coverage";
                    else if(line.contains("graph alignment")||line.contains("Path"))error="Graph alignment and genotype path disagree. Match ExpansionHunter's --region-extension-length, catalog and reference";
                    else if(line.contains("tag"))error="The input must be an ExpansionHunter graph BAMlet with the original XG:Z tag";
                    else if(error==null)error="The original caller reported an error. Check the matching genotype, graph BAM, catalog and index";
                }
            }
        }
        return new Messages(lengths,unpaired,inconsistent,warnings,error);
    }
    private static List<String[]> table(Path p,String header) throws IOException {
        List<String[]> rows=new ArrayList<>();
        if(!Files.isRegularFile(p))throw new IOException("Original caller omitted "+p.getFileName());
        try(var in=Files.newBufferedReader(p)){
            if(!header.equals(in.readLine()))throw new IOException("Unexpected original column header in "+p.getFileName());
            for(String line;(line=in.readLine())!=null;){
                var row=line.split("\t",-1);if(row.length!=3)throw new IOException("Incomplete original row in "+p.getFileName());rows.add(row);
            }
        }
        return rows;
    }
    static long shapes(Path p) throws Exception {
        if(!Files.isRegularFile(p))throw new IOException("Original caller omitted "+p.getFileName());
        var factory=XMLInputFactory.newInstance();factory.setProperty(XMLInputFactory.SUPPORT_DTD,false);factory.setProperty(XMLInputFactory.IS_SUPPORTING_EXTERNAL_ENTITIES,false);
        long shapes=0;boolean root=false;
        try(var in=Files.newInputStream(p)){
            var xml=factory.createXMLStreamReader(in);
            try{
                while(xml.hasNext())if(xml.next()==XMLStreamConstants.START_ELEMENT){
                    String tag=xml.getLocalName();
                    if(!root){if(!tag.equals("svg"))throw new IOException("Expected SVG root in "+p.getFileName());root=true;}
                    else if(Set.of("rect","line","path","polygon","polyline","text").contains(tag))shapes++;
                }
            }finally{xml.close();}
        }
        if(!root||shapes==0)throw new IOException("Original caller produced an empty figure "+p.getFileName());
        return shapes;
    }
    static void validate(Path original,Path work,List<String> ids,Map<String,String> variants,Calls calls,Messages log,List<String> warnings) throws Exception {
        var phases=new HashMap<String,Integer>();var best=new HashMap<String,Double>();var ties=new HashMap<String,Integer>();
        for(var r:table(original.resolve("plot.phasing.tsv"),"LocusId\tDiplotype\tScore")){
            if(!ids.contains(r[0])||r[1].isBlank())throw new IOException("Unexpected locus or empty diplotype in original phasing table");
            double score=FollowupSupport.finite(r[2],"original phasing score");
            phases.merge(r[0],1,Integer::sum);
            if(!best.containsKey(r[0])||score>best.get(r[0])){best.put(r[0],score);ties.put(r[0],1);}
            else if(score==best.get(r[0]))ties.merge(r[0],1,Integer::sum);
        }
        var seen=new HashSet<String>();int capped=0,zero=0;
        for(var r:table(original.resolve("plot.metrics.tsv"),"VariantId\tGenotype\tAlleleDepth")){
            String locus=variants.get(r[0]);if(locus==null||!seen.add(r[0]))throw new IOException("Unexpected or repeated original metric variant "+r[0]);
            Integer limit=log.fragments().get(locus);if(limit==null||limit<=0)throw new IOException("Missing fragment-length estimate for "+locus);
            int[] expected=calls.copies().get(r[0]).clone();
            for(int i=0;i<expected.length;i++)if(expected[i]>limit){expected[i]=limit;capped++;}
            int[] actual=Arrays.stream(r[1].split("/",-1)).mapToInt(Integer::parseInt).toArray();Arrays.sort(actual);Arrays.sort(expected);
            String[] depths=r[2].split("/",-1);
            if(!Arrays.equals(expected,actual)||depths.length!=expected.length)throw new IOException("Original plotted repeat genotype disagrees with VCF and fragment-length cap for "+r[0]);
            for(String s:depths){double v=FollowupSupport.finite(s,"original allele depth");if(v<0)throw new IOException("Negative original allele depth");if(v==0)zero++;}
        }
        if(seen.size()!=variants.size())throw new IOException("Incomplete original metrics table. Check caller.log before using any locus");
        int tied=0;
        try(var t=VariantScoreAnalysis.output(work,"figures.tsv","locus","variant_count","diplotypes","max_score_ties","mean_fragment_length","svg","svg_elements")){
            for(String id:ids){
                if(!phases.containsKey(id)||!log.fragments().containsKey(id))throw new IOException("Missing original phasing or fragment information for "+id);
                Path svg=original.resolve("plot."+id+".svg");long count=shapes(svg);int tie=ties.get(id);if(tie>1)tied++;
                t.printRecord(id,Collections.frequency(variants.values(),id),phases.get(id),tie,log.fragments().get(id),"original/"+svg.getFileName(),count);
            }
        }
        if(capped>0)warnings.add("WARNING. REViewer capped "+capped+" input allele counts at the numeric mean fragment length. Use the original VCF for genotypes beyond the plotted limit.");
        if(zero>0)warnings.add("WARNING. "+zero+" plotted alleles have zero matched-base depth. Check their repeat copy counts, coverage and read pileups.");
        if(tied>0)warnings.add("WARNING. Multiple diplotypes tie for the largest phasing score at "+tied+" loci. Inspect all candidates in original/plot.phasing.tsv.");
    }
    private static void analyze(Map<String,String> o,Path work,Map<String,Object> manifest,List<String>warnings) throws Exception {
        Path exe=runtime(o);
        long deadline=System.nanoTime()+TimeUnit.SECONDS.toNanos(FollowupSupport.integer(o,"timeout-seconds",3600,1,Integer.MAX_VALUE));
        Path version=work.getParent().resolve("version.log");
        if(execute(List.of(exe.toString(),"--version"),version,deadline)!=0||!Files.readString(version).trim().equals("REViewer v0.2.7"))
            throw new VariantScoreAnalysis.Unavailable("Use the verified Illumina REViewer v0.2.7 executable with --executable");
        Path ref=required(o,"reference"),reads=required(o,"reads"),catalog=required(o,"catalog"),vcf=required(o,"vcf");
        if(!Files.isRegularFile(Path.of(ref+".fai"))||Files.size(Path.of(ref+".fai"))==0)throw new VariantScoreAnalysis.Unavailable("Run samtools faidx on the matching FASTA and retry with its adjacent .fai");
        Path index=bamIndex(reads);
        try(var sam=SamReaderFactory.makeDefault().validationStringency(ValidationStringency.SILENT).open(reads)){
            if(sam.getFileHeader().getSortOrder()==SAMFileHeader.SortOrder.queryname)throw new IOException("Coordinate-sort the graph BAMlet using samtools sort and recreate its index");
        }
        int flank=FollowupSupport.integer(o,"region-extension-length",1000,1,Integer.MAX_VALUE);
        var ids=requested(FollowupSupport.required(o,"locus"));var variants=variants(catalog,ids);
        Path stage=Files.createDirectory(work.resolve("input")),original=Files.createDirectory(work.resolve("original"));Path staged=stage.resolve("selected.vcf");
        Calls calls=stageVcf(vcf,staged,variants.keySet());
        if(calls.adapted()>0)warnings.add("WARNING. Staged "+calls.adapted()+" selected VCF records for the original fixed parser by placing REPCN third or adding its required INFO delimiter. Repeat counts and the input file were preserved.");
        var argv=List.of(exe.toString(),"--reads",reads.toString(),"--vcf",staged.toString(),"--reference",ref.toString(),"--catalog",catalog.toString(),"--locus",String.join(",",ids),"--region-extension-length",""+flank,"--output-prefix",original.resolve("plot").toString());
        manifest.put("runtime_version","0.2.7");manifest.put("execution_argv",argv);manifest.put("bam_index",index.toString());manifest.put("flank_bp",flank);
        manifest.put("catalog_sha256",FollowupSupport.hash(catalog));manifest.put("vcf_sha256",FollowupSupport.hash(vcf));manifest.put("fasta_index_sha256",FollowupSupport.hash(Path.of(ref+".fai")));
        Path log=work.getParent().resolve("caller.log");int rc=execute(argv,log,deadline);Messages observed=messages(log);
        if(rc!=0||observed.error()!=null)throw new IOException("REViewer exited "+rc+". "+Objects.requireNonNullElse(observed.error(),"Check the original input files and options")+". Inspect private caller.log");
        if(observed.warnings()>0)warnings.add("WARNING. Original REViewer logged "+observed.warnings()+" warnings, including "+observed.unpaired()+" unpaired reads and "+observed.inconsistent()+" inconsistent alignments. Review private caller.log, graph BAM and locus coverage.");
        validate(original,work,ids,variants,calls,observed,warnings);
        manifest.put("original_warning_messages",observed.warnings());manifest.put("unpaired_reads",observed.unpaired());manifest.put("inconsistent_alignments",observed.inconsistent());
        FollowupSupport.removeTree(stage);
    }
}
