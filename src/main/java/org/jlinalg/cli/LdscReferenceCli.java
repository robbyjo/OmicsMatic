/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.regex.Pattern;
import java.util.zip.GZIPOutputStream;
import org.jlinalg.genetics.LdscLdScores;
import org.jlinalg.genetics.PlinkBedDataset;
import static org.jlinalg.cli.LdscToolsCli.*;

/** Captured hard-call reference LD scores and explicit annotation/count populations. */
public final class LdscReferenceCli {
    static final String PROFILE="native-ldsc-reference-preparation-cbiit302-v1";
    static final String SCOPE="Native Java reference LD scores from a declared diploid hard-call BED/BIM/FAM population, one selected chromosome, explicit FID/IID selection, reference-table order, annotation mode, coordinate units, source chunk size and strict MAF threshold. Selected CBIIT 3.0.2 source-chunked estimator; negative unbiased r2 contributions/scores and source MAF boundary/fallback behavior are retained. No ancestry, unrelatedness, assembly, map interpolation, allele/identifier repair, annotation construction, GWAS munging, liability conversion or whole-paper reproduction is inferred. Analysis needs the complete current source-build JAR and Java 17+, with no Python/R/bitarray runtime or installation.";
    static final String ACTION="Require exit 0, COMPLETED.json and analysis.json result_admitted=true. SKIP3 means dependent analysis skipped: supply the named permitted input or complete current runtime, or choose a separately qualified method/scope. FAIL2 means no complete result admitted: retain exact inputs, partials and the failed attempt; read FAILURE.txt/WARNINGS.md, correct the named input, population, map, model, numerical, storage/heap or capacity issue and retry NEW output. Do not repair IDs, round dosages/continuous annotations, force positive scores, replace missing diagnostics or drop failed SNPs/samples/pairs to obtain success. A preflight/filtering record is not the requested completed LD-score analysis. Review source chunk expansion, count populations and every observed warning before interpretation.";
    private static final class State {Path owned;}
    private static final class Skipped extends IOException {private static final long serialVersionUID=1L;Skipped(String why){super(why);}Skipped(String why,Throwable cause){super(why,cause);}}
    private LdscReferenceCli(){ }
    public static void main(String[] args){System.exit(run(args,System.out,System.err));}
    /** Outer entry point remains usable when a backend class is unavailable. */
    public static int run(String[] args,PrintStream output,PrintStream error) {
        State state=new State();
        try{return Backend.execute(args,output,error,state);}
        catch(Exception cause){return failed(state,cause,error);}
        catch(LinkageError cause){return failed(state,new Skipped("Required Java backend unavailable; use the complete current source-build JAR and Java 17+: "+cause,cause),error);}
        catch(OutOfMemoryError cause){return failed(state,new IOException("Heap exhausted; preserve inputs and partials, review complete-model resource limits and retry NEW output with sufficient permitted heap",cause),error);}
    }
    private static int failed(State state,Exception cause,PrintStream error) {
        int code=cause instanceof Skipped||cause instanceof NoSuchFileException||cause instanceof AccessDeniedException||cause instanceof SecurityException?3:2;String status=code==3?"SKIP3_DEPENDENT_ANALYSIS_SKIPPED":"FAIL2_NO_RESULT_ADMITTED";String message=status+": "+cause+"\nREQUIRED ACTIONS: "+ACTION+"\n";
        if(state.owned!=null)try {
            Files.deleteIfExists(state.owned.resolve("COMPLETED.json"));Path analysis=state.owned.resolve("analysis.json");if(Files.exists(analysis))Files.move(analysis,state.owned.resolve("unadmitted-analysis.json"));
            // JDK-only fallback also records failure when the JSON backend is missing.
            Files.writeString(analysis,"{\"profile\":\""+PROFILE+"\",\"result_admitted\":false,\"status\":\""+status+"\",\"required_actions_file\":\"FAILURE.txt\"}\n",StandardCharsets.UTF_8,StandardOpenOption.CREATE_NEW);
            Files.writeString(state.owned.resolve("FAILURE.txt"),message,StandardCharsets.UTF_8,StandardOpenOption.CREATE_NEW);Files.writeString(state.owned.resolve("WARNINGS.md"),"\n## "+status+"\n\n"+message,StandardCharsets.UTF_8,StandardOpenOption.CREATE,StandardOpenOption.APPEND);
        }catch(IOException recording){message+="Failure recording also failed: "+recording+"\n";}
        error.print(message);error.flush();return code;
    }
    private record SampleKey(String family,String individual) { }
    private record Ref(List<String> ids,double[] coordinates,double[][] annotation,boolean bom) { }
    private record Source(Path original,String member,NextflowFiles.Identity identity) { }
    private record Io(long sourceFile,long sourceTotal,long outputFile,long outputTotal,int tableLine) { }
    private record Resources(LdscLdScores.Limits numeric,PlinkBedDataset.Limits bed,Io io) { }
    private static final class Backend {
        private static final Pattern DECIMAL=Pattern.compile("[+-]?(?:[0-9]+(?:\\.[0-9]*)?|\\.[0-9]+)(?:[eE][+-]?[0-9]+)?");
        private Backend(){ }
        static int execute(String[] args,PrintStream output,PrintStream error,State state)throws Exception {
            if(args.length==0||args.length==1&&args[0].equals("--help")){output.println("java -cp OMICSMATIC_JAR org.jlinalg.cli.LdscReferenceCli --request UTF8_JSON\nRequired schema1 fields: schema_version,analysis=ld-scores,bed_prefix,reference_table,sample_table (path or null for all FAM),print_variants (path or null),print_policy (all-retained with null; source-membership or require-retained with a file),annotation_mode (unpartitioned/binary/continuous),annotations (ordered labels; unpartitioned=[base]),coordinate_units (cm/bp/retained-snp-index),window,chunk_size,minimum_maf,allow_whole_reference (boolean),limits (standard or explicit numeric/bed/io maps),out NEW,data_provenance,sample_provenance,coordinate_provenance,annotation_provenance. Optional export_panel (boolean, default false) writes reference.annot.gz and reference.frq for every retained marker on one sorted autosome, including unprinted markers. Use prefix reference for both --ref-ld and --frqfile in ldsc-tools partitioned --overlap-annot true. Review docs/literature/ldsc-reference-panels.md before regression. Use --default-limits to inspect standard limits.\nReference literal TSV header: variant<TAB>coordinate, followed by declared annotation labels for binary/continuous mode. Exact selected BIM order; no sorting/join/deduplication. cm values are the declared finite map; bp values must equal BIM positions. For retained-snp-index, every coordinate field is the literal retained-index; ordinals are derived after the explicit genotype filter. Sample table: FID<TAB>IID, exact unique pairs in declared order. Print table: variant header and unique exact IDs; print policy controls missing IDs and affects output rows only.\nA cheap unpartitioned self-score pass previews the retained population and graph before requested pair accumulation. Whole-reference graphs require allow_whole_reference=true after review; source chunk expansion/fallback is not changed silently. Outputs include exact source captures, full-precision scores.tsv, standard reference.l2.ldscore.gz, M/M_5_50, optional binary overlaps, full filter/map/sample/chunk audits, checksums and admission records.\n"+SCOPE+"\n"+ACTION);output.flush();return output.checkError()?2:0;}
            if(args.length==1&&args[0].equals("--default-limits")){output.println(NextflowJson.json(resourceMap(standard())));output.flush();return output.checkError()?2:0;}
            require(args.length==2&&args[0].equals("--request"),"Use --request JSON, --default-limits or --help");Path request=regular(Path.of(args[1]));var requestIdentity=NextflowFiles.identity(request,1048576,()->{});byte[] requestBytes=NextflowFiles.bytes(request,1048576);require(requestIdentity.pin().equals(pin(requestBytes)),"Request changed during capture");Map<?,?> m=NextflowFiles.object(NextflowParameters.parse(NextflowFiles.utf8(requestBytes),1048576,200000));
            var required = new LinkedHashMap<>(m);
            boolean export = Boolean.TRUE.equals(m.get("export_panel"));
            if (m.containsKey("export_panel"))
                require(required.remove("export_panel") instanceof Boolean, "export_panel must be a JSON boolean");
            NextflowFiles.keys(required,"schema_version","analysis","bed_prefix","reference_table","sample_table","print_variants","print_policy","annotation_mode","annotations","coordinate_units","window","chunk_size","minimum_maf","allow_whole_reference","limits","out","data_provenance","sample_provenance","coordinate_provenance","annotation_provenance");NextflowFiles.integer(m.get("schema_version"),1,1);if(!NextflowFiles.text(m.get("analysis")).equals("ld-scores"))throw new Skipped("Unsupported requested analysis; no estimator substitution");
            Resources resources=resources(m.get("limits"));String mode=NextflowFiles.text(m.get("annotation_mode")),units=NextflowFiles.text(m.get("coordinate_units"));if(!Set.of("unpartitioned","binary","continuous").contains(mode)||!Set.of("cm","bp","retained-snp-index").contains(units))throw new Skipped("Unsupported annotation or coordinate model: "+mode+" / "+units);
            var names=new ArrayList<String>();var seen=new HashSet<String>();for(Object o:NextflowFiles.list(m.get("annotations"))){String name=label(NextflowFiles.text(o));require(seen.add(name)&&!Set.of("variant","coordinate").contains(name),"Unique annotation labels distinct from reference headers required");names.add(name);}require(!names.isEmpty()&&names.size()<=resources.numeric().maximumAnnotations()&&(!mode.equals("unpartitioned")||names.equals(List.of("base"))),"Declare all annotation labels; unpartitioned uses exactly [base]");
            double window=number(m.get("window")),maf=number(m.get("minimum_maf"));require(window>=0&&maf>=0&&maf<=.5,"Nonnegative finite window and MAF in [0,.5] required");if(units.equals("retained-snp-index"))require(window==Math.rint(window),"SNP-count window must be an integer");int chunk=(int)NextflowFiles.integer(m.get("chunk_size"),1,Integer.MAX_VALUE);require(m.get("allow_whole_reference") instanceof Boolean,"Declare allow_whole_reference explicitly");boolean allowWhole=(Boolean)m.get("allow_whole_reference");
            var provenance=new LinkedHashMap<String,Object>();for(String key:List.of("data_provenance","sample_provenance","coordinate_provenance","annotation_provenance"))provenance.put(key,label(NextflowFiles.text(m.get(key))));
            Path prefix=resolve(request.getParent(),m.get("bed_prefix")),reference=regular(resolve(request.getParent(),m.get("reference_table"))),samples=m.get("sample_table")==null?null:regular(resolve(request.getParent(),m.get("sample_table"))),printFile=m.get("print_variants")==null?null:regular(resolve(request.getParent(),m.get("print_variants")));String printPolicy=NextflowFiles.text(m.get("print_policy"));require(printFile==null?printPolicy.equals("all-retained"):Set.of("source-membership","require-retained").contains(printPolicy),"Declare print file/policy consistently; reference_table defines contributors, not a print-only list");var inputs=new ArrayList<Path>(List.of(request,regular(Path.of(prefix+".bed")),regular(Path.of(prefix+".bim")),regular(Path.of(prefix+".fam")),reference));var sourceMembers=new ArrayList<String>(List.of("source-request.json","source-bed/reference.bed","source-bed/reference.bim","source-bed/reference.fam","source-reference.tsv"));if(samples!=null){inputs.add(samples);sourceMembers.add("source-samples.tsv");}if(printFile!=null){inputs.add(printFile);sourceMembers.add("source-print-variants.tsv");}
            Path dest=destination(resolve(request.getParent(),m.get("out")),inputs);Map<String,Object> runtime=runtimeBinding();Files.createDirectories(dest.getParent());Files.createDirectory(dest);state.owned=dest;Files.createDirectory(dest.resolve("source-bed"));write(dest.resolve("WARNINGS.md"),"# Reference LD scores: scope and required actions\n\n"+SCOPE+"\n\n**REQUIRED ACTIONS:** "+ACTION+"\n\nThe preflight pass establishes the selected/filtered population before requested pair accumulation. Only a final checked completion admits the requested preparation. Full/common counts and overlaps describe distinct reference populations. No later trait model or outer testing family is inferred.\n");Files.write(dest.resolve("source-request.json"),requestBytes,StandardOpenOption.CREATE_NEW);
            var sources=new ArrayList<Source>();sources.add(new Source(request,"source-request.json",requestIdentity));long sourceBytes=requestBytes.length;
            for(int i=1;i<inputs.size();i++){String member=sourceMembers.get(i);var identity=NextflowFiles.identity(inputs.get(i),resources.io().sourceFile(),Backend::check);sourceBytes=Math.addExact(sourceBytes,identity.pin().bytes());require(sourceBytes<=resources.io().sourceTotal(),"Complete source capture exceeds total input-byte limit");Source source=new Source(inputs.get(i),member,identity);capture(source,dest,resources.io());sources.add(source);}
            Ref ref=reference(dest.resolve("source-reference.tsv"),names,mode,units,resources);OutputBudget budget=new OutputBudget(resources.io());
            try(var data=PlinkBedDataset.open(dest.resolve("source-bed/reference"),new HashSet<>(ref.ids()),resources.bed())) {
                var variants=data.selectedVariants();require(variants.size()==ref.ids().size(),"Complete selected BIM/reference population required");for(int i=0;i<variants.size();i++){require(variants.get(i).id().equals(ref.ids().get(i)),"Reference rows must match exact selected BIM order; no inferred join");if(units.equals("bp"))require(ref.coordinates()[i]==variants.get(i).position(),"bp coordinates must equal selected BIM positions; provide consistent reference/map metadata");}
                String chromosome=variants.get(0).chromosome();if(variants.stream().anyMatch(v->!v.chromosome().equals(chromosome)))throw new Skipped("This reference workflow requires one selected chromosome. Supply separate declared chromosome jobs; no chromosome joining is inferred.");
                int[] keep=samples(data,samples==null?null:dest.resolve("source-samples.tsv"),resources.io().tableLine());double[] ordinal=new double[variants.size()];for(int i=0;i<ordinal.length;i++)ordinal[i]=i;
                var pre=LdscLdScores.fromPlink(data,keep,ordinal,null,false,0,1,maf,resources.numeric());int[] kept=pre.retainedInputIndices();double[] coordinates=ref.coordinates().clone();boolean[] retained=new boolean[variants.size()];for(int i:kept)retained[i]=true;
                if(units.equals("retained-snp-index")){int position=0;for(int i=0;i<coordinates.length;i++){coordinates[i]=position;if(retained[i])position++;}}
                double[] selectedCoordinates=new double[kept.length];for(int i=0;i<kept.length;i++)selectedCoordinates[i]=coordinates[kept[i]];var graph=LdscLdScores.pairing(selectedCoordinates,window,chunk);
                writePopulation(dest,budget,data,variants,keep,pre,coordinates,units);writeGraph(dest.resolve("pairing-preview.tsv"),budget,graph);writeNominal(dest.resolve("retained-graph.tsv"),budget,graph,kept);var preview=new LinkedHashMap<String,Object>();preview.put("profile",PROFILE);preview.put("component_only",true);preview.put("complete_analysis_admitted",false);preview.put("retained_variants",kept.length);preview.put("requested_pairs",graph.correlations());preview.put("requested_chunk_size",chunk);preview.put("effective_chunk_size",graph.effectiveChunkSize());preview.put("whole_reference_graph",graph.correlations()==(long)kept.length*(kept.length+1L)/2);NextflowFiles.writeJson(dest.resolve("preflight.json"),preview);
                if((Boolean)preview.get("whole_reference_graph")&&!allowWhole)throw new Skipped("The actual selected source chunk graph spans the whole retained reference. Review map, chunk size, population and resources; explicitly set allow_whole_reference=true only if this is intended. No requested pair accumulation performed.");
                boolean[] printed=printSelection(dest,budget,printFile==null?null:dest.resolve("source-print-variants.tsv"),printPolicy,variants,pre,resources.io().tableLine());int printedCount=0;for(boolean selected:printed)if(selected)printedCount++;
                var result=LdscLdScores.fromPlink(data,keep,coordinates,ref.annotation(),!mode.equals("continuous"),window,chunk,maf,resources.numeric());require(result.variantAudit().equals(pre.variantAudit())&&Arrays.equals(result.retainedInputIndices(),kept)&&result.correlations()==graph.correlations()&&result.chunks().equals(graph.chunks()),"Population or source graph changed after preflight; no result admitted");
                String scoreChromosome = export ? writePanel(dest, budget, names, variants, kept, ref, result,
                        resources.bed().maximumLineBytes()) : chromosome;
                writeScores(dest,budget,names,variants,result,printed,scoreChromosome);writeCounts(dest,budget,names,result);writeGraph(dest.resolve("chunk-graph.tsv"),budget,graph);
                var model=new LinkedHashMap<String,Object>();model.put("profile",PROFILE);model.put("annotations",names);model.put("annotation_mode",mode);model.put("coordinate_units",units);model.put("window",window);model.put("minimum_maf",maf);model.put("requested_chunk_size",chunk);model.put("effective_chunk_size",result.effectiveChunkSize());model.put("input_variants",result.inputVariants());model.put("retained_variants",kept.length);model.put("selected_samples",result.samples());model.put("reference_chromosome",chromosome);model.put("correlations",result.correlations());model.put("beyond_nominal_window_pairs",result.beyondNominalWindowPairs());model.put("peak_cached_genotype_cells",result.peakCachedGenotypeCells());model.put("estimated_retained_bytes",result.estimatedRetainedBytes());model.put("unique_full_reference_variants",kept.length);model.put("unique_common_reference_variants",result.commonVariants());model.put("diagnostic_tables",List.of("filter-audit.tsv","variant-map.tsv","selected-samples.tsv","pairing-preview.tsv","retained-graph.tsv","chunk-graph.tsv","scores.tsv","annotation-counts.tsv","print-selection.tsv"));model.put("limits",resourceMap(resources));
                if (export) {
                    model.put("retained_panel", Map.of("annotations", "reference.annot.gz", "frequencies", "reference.frq",
                            "rows", kept.length, "chromosome", scoreChromosome, "cm_source", "BIM",
                            "frequency", "Selected-sample MAF before the common-SNP filter"));
                    Files.writeString(dest.resolve("WARNINGS.md"),
                            "\n## Check the panel before partitioned regression\n\nUse reference.annot.gz and reference.frq from this run together. Both contain all "
                            + kept.length + " retained markers, including any omitted from the " + printedCount
                            + " printed scores. CM comes from the BIM. Review the scoring map in variant-map.tsv. Preserve MAF precision for the strict 5% filter. Verify assembly, ancestry, matching regression weights and M before fitting.\n",
                            StandardCharsets.UTF_8, StandardOpenOption.APPEND);
                }
                model.put("print_policy",printPolicy);model.put("printed_variants",printedCount);NextflowFiles.writeJson(dest.resolve("model.json"),model);
                Files.writeString(dest.resolve("WARNINGS.md"),"\n## Observed source/model warnings\n\n"+String.join("\n\n",result.warnings())+"\n\nPrint selection affects score rows only. Counts, overlaps and contributions still describe the complete retained reference; inspect print-selection.tsv.\n",StandardCharsets.UTF_8,StandardOpenOption.APPEND);
                check();for(Source source:sources){require(NextflowFiles.identity(source.original(),Math.max(1048576,resources.io().sourceFile()),Backend::check).equals(source.identity()),"Original source changed: "+source.member());require(NextflowFiles.pin(dest.resolve(source.member()),Math.max(1048576,resources.io().sourceFile()),Backend::check).equals(source.identity().pin()),"Captured source changed: "+source.member());}require(runtime.equals(runtimeBinding()),"Program code artifact changed during preparation");
                var inputPins=new TreeMap<String,Object>();for(Source source:sources)inputPins.put(source.member(),source.identity().pin());NextflowFiles.writeJson(dest.resolve("captured-inputs.json"),inputPins);var report=new LinkedHashMap<String,Object>(provenance);report.put("profile",PROFILE);report.put("result_admitted",true);report.put("runtime_code",runtime);report.put("whole_tool_qualified",false);report.put("whole_goal_complete",false);report.put("reference_utf8_bom_present",ref.bom());report.put("raw_bim_variants",data.variantCount());report.put("raw_fam_samples",data.samples().size());report.put("selected_samples",result.samples());report.put("input_variants",result.inputVariants());report.put("retained_variants",kept.length);report.put("print_policy",printPolicy);report.put("printed_variants",printedCount);report.put("observed_warnings",result.warnings());NextflowFiles.writeJson(dest.resolve("analysis.json"),report);
            }
            var manifest=new TreeMap<String,Object>();long computedBytes=0;var captured=new HashSet<String>();for(Source source:sources)captured.add(source.member());try(var paths=Files.walk(dest)){for(Path p:paths.filter(Files::isRegularFile).sorted().toList()){String member=dest.relativize(p).toString().replace('\\','/');boolean input=captured.contains(member);var pPin=NextflowFiles.pin(p,input?Math.max(1048576,resources.io().sourceFile()):resources.io().outputFile(),Backend::check);if(!input)computedBytes=Math.addExact(computedBytes,pPin.bytes());manifest.put(member,pPin);}}require(computedBytes<=resources.io().outputTotal(),"Complete computed/admin output exceeds total output byte capacity");NextflowFiles.writeJson(dest.resolve("manifest.json"),manifest);
            output.println("PASS native LD-score reference preparation. READ "+dest.resolve("WARNINGS.md"));output.flush();error.flush();require(!output.checkError()&&!error.checkError(),"Console recording failed; no result admitted");NextflowFiles.writeJson(dest.resolve("COMPLETED.json"),Map.of("status","PASS_NATIVE_REFERENCE_LD_SCORES","profile",PROFILE,"manifest",NextflowFiles.pin(dest.resolve("manifest.json"),1048576,Backend::check)));return 0;
        }
        static void check(){if(Thread.currentThread().isInterrupted())throw new UncheckedIOException(new IOException("Reference preparation interrupted; no result admitted"));}
        static double decimalValue(String text)throws IOException{if(text.equals("0")||text.equals("0.0"))return 0;if(text.equals("1")||text.equals("1.0"))return 1;require(text.length()<=256&&DECIMAL.matcher(text).matches(),"Complete finite decimal required; no field removal/repair");double value=Double.parseDouble(text);require(Double.isFinite(value),"Nonfinite reference value");return value;}
        static Resources standard(){return new Resources(LdscLdScores.Limits.defaults(),PlinkBedDataset.Limits.defaults(),new Io(64L<<30,128L<<30,64L<<30,128L<<30,1<<20));}
        static long integer(Map<?,?> m,String name,long max)throws IOException{return NextflowFiles.integer(m.get(name),1,max);}
        static Resources resources(Object value)throws IOException {
            if(value instanceof String s){require(s.equals("standard"),"Use limits=standard or the complete numeric/bed/io maps");return standard();}
            var top=NextflowFiles.object(value);NextflowFiles.keys(top,"numeric","bed","io");var n=NextflowFiles.object(top.get("numeric"));var d=NextflowFiles.object(top.get("bed"));var i=NextflowFiles.object(top.get("io"));
            NextflowFiles.keys(n,"maximum_variants","maximum_samples","maximum_annotations","maximum_output_cells","maximum_cached_genotype_cells","maximum_pairs","maximum_multiply_adds","maximum_estimated_bytes");NextflowFiles.keys(d,"maximum_samples","maximum_variants","maximum_selected_variants","maximum_metadata_bytes","maximum_estimated_retained_bytes","maximum_line_bytes");NextflowFiles.keys(i,"maximum_source_file_bytes","maximum_total_source_bytes","maximum_output_file_bytes","maximum_total_output_bytes","maximum_table_line_bytes");
            return new Resources(new LdscLdScores.Limits((int)integer(n,"maximum_variants",Integer.MAX_VALUE),(int)NextflowFiles.integer(n.get("maximum_samples"),3,Integer.MAX_VALUE),(int)integer(n,"maximum_annotations",Integer.MAX_VALUE),integer(n,"maximum_output_cells",Long.MAX_VALUE),integer(n,"maximum_cached_genotype_cells",Long.MAX_VALUE),integer(n,"maximum_pairs",Long.MAX_VALUE),integer(n,"maximum_multiply_adds",Long.MAX_VALUE),integer(n,"maximum_estimated_bytes",Long.MAX_VALUE)),new PlinkBedDataset.Limits((int)integer(d,"maximum_samples",Integer.MAX_VALUE),integer(d,"maximum_variants",Long.MAX_VALUE),(int)integer(d,"maximum_selected_variants",Integer.MAX_VALUE),integer(d,"maximum_metadata_bytes",Long.MAX_VALUE),integer(d,"maximum_estimated_retained_bytes",Long.MAX_VALUE),(int)NextflowFiles.integer(d.get("maximum_line_bytes"),16,Integer.MAX_VALUE-8)),new Io(integer(i,"maximum_source_file_bytes",Long.MAX_VALUE),integer(i,"maximum_total_source_bytes",Long.MAX_VALUE),integer(i,"maximum_output_file_bytes",Long.MAX_VALUE),integer(i,"maximum_total_output_bytes",Long.MAX_VALUE),(int)NextflowFiles.integer(i.get("maximum_table_line_bytes"),64,Integer.MAX_VALUE-8)));
        }
        static Map<String,Object> resourceMap(Resources r) {
            var n=r.numeric();var d=r.bed();var i=r.io();return Map.of("numeric",Map.of("maximum_variants",n.maximumVariants(),"maximum_samples",n.maximumSamples(),"maximum_annotations",n.maximumAnnotations(),"maximum_output_cells",n.maximumOutputCells(),"maximum_cached_genotype_cells",n.maximumCachedGenotypeCells(),"maximum_pairs",n.maximumPairs(),"maximum_multiply_adds",n.maximumMultiplyAdds(),"maximum_estimated_bytes",n.maximumEstimatedBytes()),"bed",Map.of("maximum_samples",d.maximumSamples(),"maximum_variants",d.maximumVariants(),"maximum_selected_variants",d.maximumSelectedVariants(),"maximum_metadata_bytes",d.maximumMetadataBytes(),"maximum_estimated_retained_bytes",d.maximumEstimatedRetainedBytes(),"maximum_line_bytes",d.maximumLineBytes()),"io",Map.of("maximum_source_file_bytes",i.sourceFile(),"maximum_total_source_bytes",i.sourceTotal(),"maximum_output_file_bytes",i.outputFile(),"maximum_total_output_bytes",i.outputTotal(),"maximum_table_line_bytes",i.tableLine()));
        }
        static void capture(Source source,Path dest,Io io)throws IOException {
            long count=0;try(var in=Files.newInputStream(source.original(),LinkOption.NOFOLLOW_LINKS);var out=Files.newOutputStream(dest.resolve(source.member()),StandardOpenOption.CREATE_NEW)){byte[] buffer=new byte[65536];for(int n=in.read(buffer);n>=0;n=in.read(buffer)){check();count=Math.addExact(count,n);require(count<=source.identity().pin().bytes()&&count<=io.sourceFile(),"Source grew or exceeds complete capture capacity: "+source.member());out.write(buffer,0,n);}}
            require(count==source.identity().pin().bytes()&&NextflowFiles.identity(source.original(),io.sourceFile(),Backend::check).equals(source.identity())&&NextflowFiles.pin(dest.resolve(source.member()),io.sourceFile(),Backend::check).equals(source.identity().pin()),"Source changed during complete capture: "+source.member());
        }
        static Ref reference(Path path,List<String> names,String mode,String units,Resources resources)throws IOException {
            var ids=new ArrayList<String>();var unique=new HashSet<String>();var coordinate=new ArrayList<Double>();var annotation=new ArrayList<double[]>();boolean unpartitioned=mode.equals("unpartitioned"),ordinal=units.equals("retained-snp-index"),bom;
            try(var lines=new Lines(path,resources.io().tableLine())) {
                String header=lines.header();bom=lines.bom;require(header.equals("variant\tcoordinate"+(unpartitioned?"":"\t"+String.join("\t",names))),"Exact reference header and annotation order required");
                for(String line;(line=lines.next())!=null;) {
                    String[] fields=line.split("\t",-1);require(fields.length==2+(unpartitioned?0:names.size()),"Every reference row requires all fields; no blank/extra fields are removed");String id=label(fields[0]);require(unique.add(id),"Duplicate literal reference variant; no deduplication");
                    require(ids.size()<resources.numeric().maximumVariants()&&ids.size()<resources.bed().maximumSelectedVariants()&&Math.multiplyExact((long)ids.size()+1,names.size())<=resources.numeric().maximumOutputCells(),"Complete selected reference exceeds declared row/cell capacity");
                    double c;if(ordinal){require(fields[1].equals("retained-index"),"Derived SNP mode requires literal retained-index for every coordinate field");c=0;}else{c=decimalValue(fields[1]);require(coordinate.isEmpty()||c>=coordinate.get(coordinate.size()-1),"Reference coordinates must be nondecreasing; no sorting");if(units.equals("bp"))require(c>=0&&c<=9007199254740991.0&&new java.math.BigDecimal(fields[1]).compareTo(java.math.BigDecimal.valueOf((long)c))==0,"bp coordinates must be exactly representable nonnegative integers");}
                    double[] values=unpartitioned?null:new double[names.size()];if(values!=null)for(int j=0;j<values.length;j++){values[j]=decimalValue(fields[j+2]);require(!mode.equals("binary")||values[j]==0||values[j]==1,"Binary annotations require literal 0/1 values; no thresholding");}
                    ids.add(id);coordinate.add(c);annotation.add(values);
                }
            }
            require(!ids.isEmpty(),"Complete reference table must contain variants");double[] coords=new double[ids.size()];for(int i=0;i<coords.length;i++)coords[i]=coordinate.get(i);return new Ref(List.copyOf(ids),coords,unpartitioned?null:annotation.toArray(double[][]::new),bom);
        }
        static int[] samples(PlinkBedDataset data,Path path,int lineBytes)throws IOException {
            if(path==null){int[] all=new int[data.samples().size()];for(int i=0;i<all.length;i++)all[i]=i;return all;}
            var map=new HashMap<SampleKey,Integer>();for(int i=0;i<data.samples().size();i++){var s=data.samples().get(i);map.put(new SampleKey(s.familyId(),s.individualId()),i);}var selected=new ArrayList<Integer>();var seen=new HashSet<SampleKey>();
            try(var lines=new Lines(path,lineBytes)){require(lines.header().equals("FID\tIID"),"Exact FID/IID sample header required");for(String line;(line=lines.next())!=null;){String[] row=line.split("\t",-1);require(row.length==2,"Every sample row requires exactly FID and IID");var key=new SampleKey(label(row[0]),label(row[1]));require(seen.add(key),"Duplicate FID/IID selection; no individual replication");Integer index=map.get(key);require(index!=null,"Selected exact FID/IID absent from FAM: "+key);selected.add(index);}}
            require(!selected.isEmpty(),"Explicit sample selection is empty");return selected.stream().mapToInt(Integer::intValue).toArray();
        }
        static Map<String,Object> runtimeBinding()throws Exception {
            Class<?>[] required={LdscReferenceCli.class,LdscLdScores.class,PlinkBedDataset.class,NextflowFiles.class,NextflowParameters.class,NextflowJson.class,LdscToolsCli.class};Path location=Path.of(required[0].getProtectionDomain().getCodeSource().getLocation().toURI()).toRealPath();
            for(Class<?> type:required)if(!Path.of(type.getProtectionDomain().getCodeSource().getLocation().toURI()).toRealPath().equals(location))throw new Skipped("Mixed Java backend code locations; use the complete current source-build JAR or complete production classes");
            if(Files.isRegularFile(location,LinkOption.NOFOLLOW_LINKS))return Map.of("kind","packaged-jar","artifact",NextflowFiles.pin(location,4L<<30,Backend::check));
            require(Files.isDirectory(location,LinkOption.NOFOLLOW_LINKS),"Readable regular JAR or production class directory required");var members=new TreeMap<String,Object>();try(var paths=Files.walk(location)){for(Path p:paths.filter(Files::isRegularFile).toList()){String name=location.relativize(p).toString().replace('\\','/');for(Class<?> type:required){String prefix=type.getName().replace('.','/');if(name.equals(prefix+".class")||name.startsWith(prefix+"$")&&name.endsWith(".class")){members.put(name,NextflowFiles.pin(p,8L<<20,Backend::check));break;}}}}
            for(Class<?> type:required)require(members.containsKey(type.getName().replace('.','/')+".class"),"Missing required production class bytes");return Map.of("kind","production-classes-directory","required_source_groups_with_nested_classes",members);
        }
        static String value(Object x){return x==null?"NA":x.toString();}
        static void writePopulation(Path dest,OutputBudget budget,PlinkBedDataset data,List<PlinkBedDataset.Variant> variants,int[] samples,LdscLdScores.Result pre,double[] coords,String units)throws IOException {
            try(var writer=budget.writer(dest.resolve("filter-audit.tsv"),false)) {
                writer.write("input_row\tvariant\tretained\tdecision\tcalled\tmissing\tallele2_frequency\tmaf\tobserved_mean\tpopulation_sd\tgenotype_sha256\n");for(var a:pre.variantAudit()){check();writer.write(a.inputIndex()+"\t"+variants.get(a.inputIndex()).id()+"\t"+a.retained()+"\t"+a.decision()+"\t"+a.called()+"\t"+a.missing()+"\t"+value(a.allele2Frequency())+"\t"+value(a.maf())+"\t"+value(a.imputedMean())+"\t"+value(a.populationStandardDeviation())+"\t"+a.genotypeSha256()+"\n");}
            }
            int[] row=new int[variants.size()];Arrays.fill(row,-1);int[] kept=pre.retainedInputIndices();for(int i=0;i<kept.length;i++)row[kept[i]]=i;
            try(var writer=budget.writer(dest.resolve("variant-map.tsv"),false)){writer.write("input_row\tvariant\tsource_bim_ordinal\tchromosome\tbp\tcoordinate_units\tcoordinate_used\tretained_row\n");for(int i=0;i<variants.size();i++){check();var v=variants.get(i);writer.write(i+"\t"+v.id()+"\t"+v.ordinal()+"\t"+v.chromosome()+"\t"+v.position()+"\t"+units+"\t"+(row[i]<0?"NA":Double.toString(coords[i]))+"\t"+(row[i]<0?"NA":Integer.toString(row[i]))+"\n");}}
            try(var writer=budget.writer(dest.resolve("selected-samples.tsv"),false)){writer.write("FID\tIID\tfam_ordinal\n");for(int i:samples){var s=data.samples().get(i);writer.write(s.familyId()+"\t"+s.individualId()+"\t"+i+"\n");}}
        }
        static void writeGraph(Path path,OutputBudget budget,LdscLdScores.Pairing graph)throws IOException {
            try(var writer=budget.writer(path,false)){writer.write("chunk\tstart_retained_row\tend_exclusive_retained_row\tleft_retained_row\n");int i=0;for(var chunk:graph.chunks()){check();writer.write(i++ +"\t"+chunk.start()+"\t"+chunk.end()+"\t"+chunk.left()+"\n");}}
        }
        static void writeNominal(Path path,OutputBudget budget,LdscLdScores.Pairing graph,int[] kept)throws IOException {
            int[] lefts=graph.nominalWindowLefts();try(var writer=budget.writer(path,false)){writer.write("retained_row\tinput_row\tnominal_window_left_retained_row\n");for(int i=0;i<kept.length;i++){check();writer.write(i+"\t"+kept[i]+"\t"+lefts[i]+"\n");}}
        }
        static String quoted(String value){return value.indexOf('"')>=0?"\""+value.replace("\"","\"\"")+"\"":value;}
        static boolean[] printSelection(Path dest,OutputBudget budget,Path path,String policy,List<PlinkBedDataset.Variant> variants,LdscLdScores.Result pre,int lineBytes)throws IOException {
            int[] kept=pre.retainedInputIndices();boolean[] print=new boolean[kept.length];var retained=new HashMap<String,Integer>();var input=new HashMap<String,Integer>();for(int i=0;i<variants.size();i++)input.put(variants.get(i).id(),i);for(int i=0;i<kept.length;i++)retained.put(variants.get(kept[i]).id(),i);var requested=new ArrayList<String>();
            if(path==null){for(int i:kept)requested.add(variants.get(i).id());}else{var seen=new HashSet<String>();try(var lines=new Lines(path,lineBytes)){require(lines.header().equals("variant"),"Exact one-column print-selection header required");for(String line;(line=lines.next())!=null;){String id=label(line);require(line.indexOf('\t')<0&&seen.add(id),"Print IDs must be unique literal single fields");requested.add(id);}}require(!requested.isEmpty(),"Explicit print selection is empty");}
            int absent=0,selected=0;try(var writer=budget.writer(dest.resolve("print-selection.tsv"),false)){writer.write("variant\tstatus\tprinted\n");for(String id:requested){Integer row=retained.get(id);String status;if(row!=null){print[row]=true;selected++;status="retained";}else{absent++;status=input.containsKey(id)?pre.variantAudit().get(input.get(id)).decision():"not-in-declared-reference";}writer.write(id+"\t"+status+"\t"+(row!=null)+"\n");}}
            if(absent>0)Files.writeString(dest.resolve("WARNINGS.md"),"\nPrint policy "+policy+": "+absent+" requested IDs are unavailable after declared reference selection/filtering. See print-selection.tsv; no identifiers are repaired.\n",StandardCharsets.UTF_8,StandardOpenOption.APPEND);
            require(!policy.equals("require-retained")||absent==0,"Strict print selection contains unavailable IDs; inspect the retained preflight/audit and supply the intended exact selection");require(selected>0,"No requested print IDs remain in the declared retained reference");return print;
        }
        // For 19/20 second-allele copies the complemented double is just above
        // .05. Pandas' default parser rounds its fixed-point spelling down to
        // .05. Scientific notation preserves both Java's double and LDSC's mask.
        private static String frequencyText(double maf) {
            if (maf == 1.0 - .95)
                return java.math.BigDecimal.valueOf(maf).movePointRight(2).toPlainString() + "E-2";
            return Double.toString(maf);
        }

        private static boolean panelToken(String value) {
            return !value.isBlank() && !value.equals(".") && !value.equals("NA")
                    && value.chars().noneMatch(c -> c == '"' || c == '\ufffd'
                        || Character.isWhitespace(c) || Character.isSpaceChar(c));
        }

        // The print mask limits regression scores only. Both companion files span
        // precisely the contributor population, before any common-SNP filter.
        private static String writePanel(Path dest, OutputBudget budget, List<String> names,
                List<PlinkBedDataset.Variant> variants, int[] kept, Ref ref,
                LdscLdScores.Result result, int maximumLineBytes) throws IOException {
            String chr = variants.get(0).chromosome().replaceFirst("(?i)^chr", "");
            require(chr.matches("[1-9]|1[0-9]|2[0-2]"),
                    "Panel export needs one autosome 1 through 22, optionally prefixed with chr");
            for (String name : names)
                require(panelToken(name) && !Set.of("CHR","BP","SNP","CM").contains(name),
                        "Panel export requires single-token annotation names distinct from CHR BP SNP CM");

            // Preserve BIM cM even for bp and retained-index windows. The genotype
            // reader numbers nonblank records, including unselected markers.
            try (var bim = new Lines(dest.resolve("source-bed/reference.bim"), maximumLineBytes);
                 var annot = budget.writer(dest.resolve("reference.annot.gz"), true);
                 var freq = budget.writer(dest.resolve("reference.frq"), false)) {
                annot.write("CHR\tBP\tSNP\tCM\t" + String.join("\t", names) + "\n");
                freq.write("CHR\tSNP\tBP\tMAF\n");
                long last = 0;
                long ordinal = -1;
                for (int i : kept) {
                    var v = variants.get(i);
                    require(panelToken(v.id()), "Panel export requires a nonmissing single-token SNP ID");
                    require(v.position() >= 1 && v.position() <= Integer.MAX_VALUE && v.position() >= last,
                            "Panel export requires sorted positive integer BP. Check BIM positions at " + v.id());
                    last = v.position();
                    String line;
                    do {
                        line = bim.next();
                        require(line != null, "Incomplete BIM while exporting " + v.id());
                        if (!line.isBlank()) ordinal++;
                    } while (ordinal < v.ordinal());
                    String[] fields = line.strip().split("[ \\t]+");
                    require(fields.length == 6 && fields[1].equals(v.id()) && fields[0].equals(v.chromosome())
                                    && Long.parseLong(fields[3]) == last,
                            "Check captured BIM order and positions at " + v.id());
                    double cm = decimalValue(fields[2]);
                    annot.write(chr + "\t" + last + "\t" + v.id() + "\t" + cm);
                    if (ref.annotation() == null) annot.write("\t1");
                    else for (double value : ref.annotation()[i]) annot.write("\t" + value);
                    annot.write('\n');
                    freq.write(chr + "\t" + v.id() + "\t" + last + "\t" + frequencyText(result.variantAudit().get(i).maf()) + "\n");
                }
            }
            return chr;
        }

        static void writeScores(Path dest,OutputBudget budget,List<String> names,List<PlinkBedDataset.Variant> variants,LdscLdScores.Result result,boolean[] printed,String chromosome)throws IOException {
            int[] kept=result.retainedInputIndices();double[][] scores=result.ldScores();
            try(var literal=budget.writer(dest.resolve("scores.tsv"),false);var standard=budget.writer(dest.resolve("reference.l2.ldscore.gz"),true)) {
                literal.write("variant\t"+String.join("\t",names)+"\n");standard.write("CHR\tSNP\tBP");for(String name:names)standard.write("\t"+quoted(names.size()==1?"L2":name+"L2"));standard.write('\n');
                for(int i=0;i<kept.length;i++){check();if(!printed[i])continue;var v=variants.get(kept[i]);literal.write(v.id());standard.write(quoted(chromosome)+"\t"+quoted(v.id())+"\t"+v.position());for(double score:scores[i]){String text=Double.toString(score);literal.write("\t"+text);standard.write("\t"+text);}literal.write('\n');standard.write('\n');}
            }
        }
        static void writeCounts(Path dest,OutputBudget budget,List<String> names,LdscLdScores.Result result)throws IOException {
            double[] full=result.annotationCounts(),common=result.commonAnnotationCounts();try(var table=budget.writer(dest.resolve("annotation-counts.tsv"),false);var m=budget.writer(dest.resolve("reference.l2.M"),false);var mCommon=budget.writer(dest.resolve("reference.l2.M_5_50"),false)){table.write("annotation\tM\tM_5_50\n");for(int i=0;i<names.size();i++){table.write(names.get(i)+"\t"+full[i]+"\t"+common[i]+"\n");if(i>0){m.write('\t');mCommon.write('\t');}m.write(Double.toString(full[i]));mCommon.write(Double.toString(common[i]));}m.write('\n');mCommon.write('\n');}
            double[][] overlap=result.annotationOverlaps(),commonOverlap=result.commonAnnotationOverlaps();if(overlap!=null){matrix(dest.resolve("reference-overlap.tsv"),budget,names,overlap);matrix(dest.resolve("reference-common-overlap.tsv"),budget,names,commonOverlap);}
        }
        static void matrix(Path path,OutputBudget budget,List<String> names,double[][] values)throws IOException {
            try(var writer=budget.writer(path,false)){writer.write("annotation\t"+String.join("\t",names)+"\n");for(int i=0;i<names.size();i++){check();writer.write(names.get(i));for(double value:values[i])writer.write("\t"+value);writer.write('\n');}}
        }
    }
    private static final class Lines implements AutoCloseable {
        private final InputStream input;private final int maximum;boolean bom;
        Lines(Path path,int maximum)throws IOException{input=new BufferedInputStream(Files.newInputStream(path,LinkOption.NOFOLLOW_LINKS),65536);this.maximum=maximum;}
        String header()throws IOException{String line=next();require(line!=null,"Complete literal TSV header required");bom=line.startsWith("\ufeff");return bom?line.substring(1):line;}
        String next()throws IOException {
            Backend.check();var line=new ByteArrayOutputStream();int b;boolean seen=false;while((b=input.read())>=0){seen=true;if(b==10)break;require(line.size()<maximum,"Complete table line exceeds declared byte capacity");line.write(b);}if(!seen)return null;byte[] raw=line.toByteArray();if(raw.length>0&&raw[raw.length-1]==13)raw=Arrays.copyOf(raw,raw.length-1);return NextflowFiles.utf8(raw);
        }
        @Override public void close()throws IOException{input.close();}
    }
    private static final class OutputBudget {
        final Io io;long total;
        OutputBudget(Io io){this.io=io;}
        Writer writer(Path path,boolean gzip)throws IOException {
            OutputStream raw=Files.newOutputStream(path,StandardOpenOption.CREATE_NEW);try{OutputStream counted=new Counted(raw,this),buffered=new BufferedOutputStream(counted,65536);OutputStream encoded=gzip?new GZIPOutputStream(buffered,65536):buffered;return new BufferedWriter(new OutputStreamWriter(encoded,StandardCharsets.UTF_8),65536);}catch(IOException|RuntimeException e){raw.close();throw e;}
        }
    }
    private static final class Counted extends FilterOutputStream {
        final OutputBudget budget;long bytes;
        Counted(OutputStream out,OutputBudget budget){super(out);this.budget=budget;}
        void reserve(int n)throws IOException{Backend.check();bytes=Math.addExact(bytes,n);budget.total=Math.addExact(budget.total,n);require(bytes<=budget.io.outputFile()&&budget.total<=budget.io.outputTotal(),"Complete computed output exceeds byte capacity; partial output is unadmitted");}
        @Override public void write(int b)throws IOException{reserve(1);out.write(b);}
        @Override public void write(byte[] b,int offset,int length)throws IOException{reserve(length);out.write(b,offset,length);}
    }
}
