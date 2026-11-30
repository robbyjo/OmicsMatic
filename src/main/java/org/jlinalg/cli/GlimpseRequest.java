/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.NextflowFiles.*;

/** Typed complete imputation cohorts; never infers a sample, sex/ploidy or author release. */
final class GlimpseRequest {
    private GlimpseRequest() { }
    enum MapPolicy { SUPPLIED, SOURCE_CONSTANT_RATE }
    enum AllelePolicy { REQUIRE_MATCH, REPORT_AND_PRESERVE, UNASSESSED }
    enum TargetKind { LIKELIHOODS, READS }
    record Variants(Path file,Path index,String format,String indexFormat) { }
    record Fasta(Path file,Path fai,String format,Path gzi) { }
    record Sample(String id,int ploidy) { }
    record Alignment(Path file,Path index,String format,String indexFormat,Sample sample) { }
    record Target(TargetKind kind,Variants likelihoods,List<Sample> samples,List<Alignment> alignments) {
        Target { samples=List.copyOf(samples);alignments=List.copyOf(alignments); }
    }
    record Settings(long seed,int threads,String chunkMode,Map<String,String> chunk,Map<String,String> phase,
                    String likelihoodField,boolean imputeReferenceOnly,boolean excludeMatchingReference,
                    boolean keepMonomorphic,boolean useGlIndels,Path initializationFile,
                    String sparseMaf,Map<String,String> readFilters) {
        Settings { chunk=Map.copyOf(chunk);phase=Map.copyOf(phase);readFilters=Map.copyOf(readFilters); }
    }
    record Task(String id,String contig,String genomeBuild,Variants reference,Path map,MapPolicy mapPolicy,
                Fasta fasta,AllelePolicy allelePolicy,Target target,Settings settings) { }
    record Limits(long wallMillis,int tasks,long inputBytes,long fileBytes,long decodedBytes,long variants,
                  long genotypeCells,int samples,long alignmentRecords,int lineCharacters,int headerCharacters,
                  long retainedBytes,int chunks,long reportRows,NextflowProcess.Limits process) { }
    record Request(Path runtime,String edition,List<Task> tasks,Limits limits) {
        Request { tasks=List.copyOf(tasks); }
    }
    static Path path(Object value)throws IOException {
        try {
            Path path=Path.of(text(value));
            if(!path.isAbsolute()||!path.normalize().equals(path))throw new IOException("Require absolute normalized literal GLIMPSE paths");
            return path;
        } catch(InvalidPathException invalid) { throw new IOException("Invalid literal GLIMPSE path",invalid); }
    }
    private static boolean bool(Object value)throws IOException {
        if(!(value instanceof Boolean flag))throw new IOException("Require an explicit Boolean GLIMPSE setting");return flag;
    }
    private static String label(Object value,boolean whitespace)throws IOException {
        String s=text(value);
        NextflowParameters.unicode(s);
        if(s.isBlank()||s.length()>1024||s.chars().anyMatch(c->Character.isISOControl(c)||!whitespace&&Character.isWhitespace(c)))
            throw new IOException("Require nonempty literal GLIMPSE labels; whitespace/sample names are not repaired");
        return s;
    }
    private static <E extends Enum<E>> E choice(Object value,Class<E> type)throws IOException {
        try { return Enum.valueOf(type,text(value)); }
        catch(IllegalArgumentException invalid) { throw new IOException("Invalid explicit GLIMPSE "+type.getSimpleName(),invalid); }
    }
    private static Variants variants(Object value)throws IOException {
        var v=object(value);keys(v,"file","index","format","index_format");
        String format=text(v.get("format")),index=text(v.get("index_format"));
        if(!(format.equals("BCF2_2")&&index.equals("CSI")||format.equals("VCF_BGZF")&&Set.of("TBI","CSI").contains(index)))
            throw new IOException("Require explicit BCF2.2/CSI or BGZF-VCF/TBI-or-CSI; conversion is separate");
        Path file=path(v.get("file")),sidecar=path(v.get("index"));
        if(file.equals(sidecar))throw new IOException("GLIMPSE variant data and index must be distinct files");
        return new Variants(file,sidecar,format,index);
    }
    private static Sample sample(Object id,Object ploidy)throws IOException {
        return new Sample(label(id,false),(int)integer(ploidy,1,2));
    }
    private static Target target(Object value,String edition,Limits limits,Fasta fasta)throws IOException {
        var t=object(value);TargetKind kind=choice(t.get("kind"),TargetKind.class);
        var samples=new ArrayList<Sample>();var names=new HashSet<String>();var alignments=new ArrayList<Alignment>();
        Variants likelihoods=null;
        if(kind==TargetKind.LIKELIHOODS) {
            keys(t,"kind","variants","samples");likelihoods=variants(t.get("variants"));
            for(Object item:list(t.get("samples"))) {
                var s=object(item);keys(s,"id","ploidy");Sample sample=sample(s.get("id"),s.get("ploidy"));
                if(samples.size()==limits.samples||!names.add(sample.id))throw new IOException("Whole GLIMPSE target sample population exceeds capacity or has duplicate IDs");
                samples.add(sample);
            }
        } else {
            keys(t,"kind","alignments");
            if(edition.equals("1.1.1"))throw new NextflowProcess.Unavailable("Original GLIMPSE1.1.1 consumes genotype likelihoods, not BAMs. Prepare exact likelihood inputs separately; no automatic caller/version substitution");
            var files=new HashSet<Path>();
            for(Object item:list(t.get("alignments"))) {
                var a=object(item);keys(a,"file","index","format","index_format","sample","ploidy");
                String format=text(a.get("format")),index=text(a.get("index_format"));
                if(!(format.equals("BAM")&&Set.of("BAI","CSI").contains(index)||format.equals("CRAM")&&index.equals("CRAI")))
                    throw new IOException("Require explicit BAM/BAI-or-CSI or CRAM/CRAI");
                if(format.equals("CRAM")&&fasta==null)
                    throw new NextflowProcess.Unavailable("GLIMPSE CRAM input requires an explicit local FASTA/FAI. Remote reference retrieval is not admitted");
                Path file=path(a.get("file")),sidecar=path(a.get("index"));Sample sample=sample(a.get("sample"),a.get("ploidy"));
                if(samples.size()==limits.samples||file.equals(sidecar)||!files.add(file)||!names.add(sample.id))
                    throw new IOException("Require the complete bounded GLIMPSE read cohort with distinct files and literal target IDs");
                samples.add(sample);alignments.add(new Alignment(file,sidecar,format,index,sample));
            }
        }
        if(samples.isEmpty())throw new IOException("An empty target list is not a complete declared GLIMPSE cohort");
        return new Target(kind,likelihoods,samples,alignments);
    }
    /** Keep the numeric token passed to the original float parser; never round a setting in Java. */
    private static String real(Object value,boolean zero,double maximum)throws IOException {
        String token;
        if(value instanceof NextflowParameters.NumberToken number)token=number.text();
        else if(value instanceof Number number)token=number.toString();
        else throw new IOException("Require a JSON numeric GLIMPSE scientific setting, not quoted text");
        if(token.length()>128||!token.matches("-?(?:0|[1-9][0-9]*)(?:\\.[0-9]+)?(?:[eE][+-]?[0-9]+)?"))
            throw new IOException("Invalid finite decimal GLIMPSE scientific setting");
        float source;
        try { source=Float.parseFloat(token); }
        catch(NumberFormatException invalid) { throw new IOException("Invalid source Float32 GLIMPSE setting",invalid); }
        if(!Float.isFinite(source)||(zero?source<0:source<=0)||source>maximum)
            throw new IOException("GLIMPSE setting is outside its source Float32 domain; no clamp/repair");
        return token;
    }
    private static Map<String,String> numeric(Object value,Set<String> integers,Set<String> reals,
                                               Set<String> allowZero)throws IOException {
        var map=object(value);var result=new TreeMap<String,String>();
        for(var entry:map.entrySet()) {
            String key=text(entry.getKey());Object raw=entry.getValue();
            if(integers.contains(key))result.put(key,Long.toString(integer(raw,allowZero.contains(key)?0:1,Integer.MAX_VALUE)));
            else if(reals.contains(key))result.put(key,real(raw,allowZero.contains(key),Float.MAX_VALUE));
            else throw new IOException("Unknown or unavailable edition-specific GLIMPSE scientific option: "+key);
        }
        return result;
    }
    private static Map<String,String> reads(Object value,Target target)throws IOException {
        if(target.kind!=TargetKind.READS) {
            if(value!=null)throw new IOException("Likelihood targets require read_filters:null; unused read settings are not applied");
            return Map.of();
        }
        var r=object(value);keys(r,"mapq","baseq","max_depth","call_indels","keep_orphan_reads","ignore_orientation",
                "check_proper_pairing","keep_failed_qc","keep_duplicates","illumina13");
        var result=new TreeMap<String,String>();
        result.put("mapq",Long.toString(integer(r.get("mapq"),0,255)));
        result.put("baseq",Long.toString(integer(r.get("baseq"),0,255)));
        result.put("max-depth",Long.toString(integer(r.get("max_depth"),10,Integer.MAX_VALUE)));
        for(String key:List.of("call_indels","keep_orphan_reads","ignore_orientation","check_proper_pairing","keep_failed_qc","keep_duplicates","illumina13"))
            if(bool(r.get(key)))result.put(key.equals("illumina13")?"illumina13+":key.replace('_','-'),"");
        return result;
    }
    private static Settings settings(Object value,String edition,Target target,Limits limits)throws IOException {
        var s=object(value);keys(s,"seed","threads","chunk_mode","chunk","phase","likelihood_field","impute_reference_only_variants",
                "exclude_matching_reference_samples","keep_monomorphic_reference_sites","use_gl_indels","initialization_file","sparse_maf","read_filters");
        long seed=integer(s.get("seed"),0,Integer.MAX_VALUE);int threads=(int)integer(s.get("threads"),1,limits.process.threads());
        String mode=text(s.get("chunk_mode"));
        if(!Set.of("RECURSIVE","SEQUENTIAL").contains(mode))throw new IOException("Require explicit original recursive/sequential chunk method");
        boolean one=edition.equals("1.1.1");
        if(one&&!mode.equals("RECURSIVE"))throw new NextflowProcess.Unavailable("Original GLIMPSE1.1.1 has the recursive chunker; no algorithm substitution");
        var chunk=numeric(s.get("chunk"),one?Set.of("window-size","buffer-size","window-count","buffer-count"):Set.of("window-count","buffer-count"),
                one?Set.of():Set.of("window-cm","window-mb","buffer-cm","buffer-mb"),Set.of());
        var phase=numeric(s.get("phase"),one?Set.of("burnin","main","pbwt-depth","pbwt-modulo","init-states","ne"):
                Set.of("burnin","main","ne","pbwt-depth","Kinit","Kpbwt"),one?Set.of():Set.of("min-gl","err-imp","err-phase","pbwt-modulo-cm"),Set.of("burnin","Kinit","Kpbwt"));
        if(phase.containsKey("main")&&Integer.parseInt(phase.get("main"))>15)throw new IOException("Original GLIMPSE main-iteration maximum is15");
        for(String key:List.of("min-gl","err-imp","err-phase"))
            if(phase.containsKey(key))real(object(s.get("phase")).get(key),false,1.0);
        Path initialization=s.get("initialization_file")==null?null:path(s.get("initialization_file"));
        if(!one&&initialization==null&&(phase.getOrDefault("Kinit","1000").equals("0")||phase.getOrDefault("Kpbwt","2000").equals("0")))
            throw new IOException("Original GLIMPSE2 zero state-selection count requires the explicit complete state-list file");
        String field=text(s.get("likelihood_field"));
        boolean impute=bool(s.get("impute_reference_only_variants")),exclude=bool(s.get("exclude_matching_reference_samples")),
                monomorphic=bool(s.get("keep_monomorphic_reference_sites")),indels=bool(s.get("use_gl_indels"));
        if(target.kind==TargetKind.LIKELIHOODS) {
            if(!Set.of("PL","GL").contains(field))throw new IOException("Require explicit original PL or GL likelihood field");
        } else if(!field.equals("NOT_APPLICABLE")||impute||indels)
            throw new IOException("READS requires likelihood_field:NOT_APPLICABLE and disabled GL-input-only flags");
        if(one&&(monomorphic||indels)||!one&&exclude)throw new IOException("Scientific flag is unavailable in the selected GLIMPSE generation");
        String sparse=null;
        if(one) { if(s.get("sparse_maf")!=null)throw new IOException("GLIMPSE1.1.1 requires sparse_maf:null"); }
        else {
            sparse=real(s.get("sparse_maf"),true,0.5);
            if(Float.parseFloat(sparse)>=0.5f)throw new IOException("Original GLIMPSE2 sparse MAF must be less than0.5");
        }
        return new Settings(seed,threads,mode,chunk,phase,field,impute,exclude,monomorphic,indels,initialization,sparse,reads(s.get("read_filters"),target));
    }
    static Request parse(Object value)throws IOException {
        var d=object(value);keys(d,"schema_version","runtime_binding","edition","tasks","limits");integer(d.get("schema_version"),1,1);
        String edition=text(d.get("edition"));
        if(!Set.of("1.1.1","2.0.1").contains(edition))throw new NextflowProcess.Unavailable("Require explicit original GLIMPSE1.1.1/2.0.1; no author-version inference");
        var l=object(d.get("limits"));keys(l,"wall_ms","tasks","input_bytes","file_bytes","decoded_bytes","variants","genotype_cells","samples",
                "alignment_records","line_characters","header_characters","retained_bytes","chunks","report_rows","process");
        var limits=new Limits(integer(l.get("wall_ms"),1,604800000),(int)integer(l.get("tasks"),1,10000),integer(l.get("input_bytes"),1,1000000000000L),
                integer(l.get("file_bytes"),1,1000000000000L),integer(l.get("decoded_bytes"),1,1000000000000000L),integer(l.get("variants"),1,Long.MAX_VALUE),
                integer(l.get("genotype_cells"),1,Long.MAX_VALUE),(int)integer(l.get("samples"),1,1000000),integer(l.get("alignment_records"),0,Long.MAX_VALUE),
                (int)integer(l.get("line_characters"),64,100000000),(int)integer(l.get("header_characters"),64,100000000),
                integer(l.get("retained_bytes"),1,1000000000000L),(int)integer(l.get("chunks"),1,1000000),integer(l.get("report_rows"),0,Long.MAX_VALUE),
                process(l.get("process")));
        var tasks=new ArrayList<Task>();var ids=new HashSet<String>();
        for(Object item:list(d.get("tasks"))) {
            if(tasks.size()==limits.tasks)throw new IOException("Complete GLIMPSE task cohort exceeds capacity; no successful prefix");
            var t=object(item);keys(t,"id","contig","genome_build","reference","genetic_map","map_policy","fasta","reference_allele_policy","target","settings");
            String id=label(t.get("id"),true),contig=label(t.get("contig"),false),build=label(t.get("genome_build"),true);
            if(!ids.add(id)||contig.contains(":"))throw new IOException("Require unique literal task IDs and an unambiguous original contig name");
            MapPolicy mapPolicy=choice(t.get("map_policy"),MapPolicy.class);Path map=t.get("genetic_map")==null?null:path(t.get("genetic_map"));
            if((map!=null)!=(mapPolicy==MapPolicy.SUPPLIED))throw new IOException("Genetic-map path and explicit supplied/constant-rate policy disagree");
            Fasta fasta=null;
            if(t.get("fasta")!=null) {
                var f=object(t.get("fasta"));keys(f,"file","fai","format","gzi");String format=text(f.get("format"));
                Path gzi=f.get("gzi")==null?null:path(f.get("gzi"));
                if(!Set.of("FASTA","FASTA_BGZF").contains(format)||(gzi!=null)!=format.equals("FASTA_BGZF"))
                    throw new IOException("Declare uncompressed FASTA with gzi:null or BGZF FASTA with its complete GZI");
                fasta=new Fasta(path(f.get("file")),path(f.get("fai")),format,gzi);
                if(fasta.file.equals(fasta.fai)||fasta.file.equals(gzi)||fasta.fai.equals(gzi))throw new IOException("FASTA, FAI and GZI must be distinct");
            }
            AllelePolicy allele=choice(t.get("reference_allele_policy"),AllelePolicy.class);
            if((fasta==null)!=(allele==AllelePolicy.UNASSESSED))throw new IOException("Without a FASTA declare UNASSESSED; supplied FASTA requires an explicit allele-check policy");
            Target target=target(t.get("target"),edition,limits,fasta);
            tasks.add(new Task(id,contig,build,variants(t.get("reference")),map,mapPolicy,fasta,allele,target,settings(t.get("settings"),edition,target,limits)));
        }
        if(tasks.isEmpty())throw new IOException("An empty task list is not a complete declared GLIMPSE cohort");
        return new Request(path(d.get("runtime_binding")),edition,tasks,limits);
    }
    private static NextflowProcess.Limits process(Object value)throws IOException {
        var p=object(value);keys(p,"wall_ms","address_space_bytes","cpu_seconds","file_bytes","open_files","workspace_bytes","file_count","processes","threads","sampled_rss_bytes","monitor_ms");
        try {
            return new NextflowProcess.Limits(integer(p.get("wall_ms"),1,604800000),integer(p.get("address_space_bytes"),16777216,1099511627776L),
                    integer(p.get("cpu_seconds"),1,604800),integer(p.get("file_bytes"),1,1000000000000L),(int)integer(p.get("open_files"),8,1048576),
                    integer(p.get("workspace_bytes"),1,1000000000000L),(int)integer(p.get("file_count"),4,1000000),(int)integer(p.get("processes"),1,4096),
                    (int)integer(p.get("threads"),1,1048576),integer(p.get("sampled_rss_bytes"),1,1099511627776L),(int)integer(p.get("monitor_ms"),1,1000));
        } catch(IllegalArgumentException invalid) { throw new IOException("Invalid explicit GLIMPSE process capacities",invalid); }
    }
}
