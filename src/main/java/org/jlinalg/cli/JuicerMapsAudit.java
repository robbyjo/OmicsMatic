/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.jlinalg.omics.contact.JuicerHic8;
import static org.jlinalg.cli.NextflowFiles.*;

/** Complete original default pre grids versus every deduplicated contact.
 * Reaggregates raw cells only; normalization fits remain original Juicer.
 */
final class JuicerMapsAudit {
    private JuicerMapsAudit(){ }
    static final Set<String> NORMALIZATIONS=Set.of("KR","VC","VC_SQRT","SCALE");
    static String sourceName(String name)throws IOException {
        if(name.codePoints().anyMatch(c->c<33||c>126))throw new IOException("Unqualified original chromosome projection; preserve the unchanged identifier");
        if(name.equalsIgnoreCase("assembly"))return "assembly";
        if(name.equalsIgnoreCase("pseudoassembly"))return "pseudoassembly";
        return name.toLowerCase(Locale.ROOT).replace("chr","").toUpperCase(Locale.ROOT);
    }
    private static long cell(int x,int y){return (long)x<<32|Integer.toUnsignedLong(y);}
    private static int number(String text)throws IOException {
        if(!text.matches("0|[1-9][0-9]*"))throw new IOException("Literal nonnegative original contact integer required");
        try{return Integer.parseInt(text);}catch(NumberFormatException invalid){throw new IOException("Original contact coordinate overflow",invalid);}
    }
    static Map<String,Object> audit(Path contacts,Path map,Map<String,Long> sizes,int minimumMapq,
                                  HicProRequest.Capacity capacity,Path reports,Runnable check)throws IOException {
        Files.createDirectory(reports);Pin contactBefore=pin(contacts,capacity.fileBytes(),check),mapBefore=pin(map,capacity.fileBytes(),check);
        var limits=new JuicerHic8.Limits(capacity.fileBytes(),capacity.bundleMembers()*32L,capacity.pixels(),capacity.bins(),100000000,250000000,10000000);
        try(var hic=new JuicerHic8(map,limits)){
            var header=hic.header();var chromosomes=header.chromosomes();
            if(chromosomes.size()!=sizes.size()+1||!chromosomes.get(0).name().equalsIgnoreCase("ALL"))throw new IOException("Complete .hic and original FASTA chromosome populations differ");
            var indices=new HashMap<String,Integer>();var offsets=new long[chromosomes.size()];long totalBases=0;int index=1;
            var projection=new LinkedHashMap<String,String>();
            for(var entry:sizes.entrySet()){
                String projected=sourceName(entry.getKey());var chromosome=chromosomes.get(index);
                if(projected.isEmpty()||projected.equalsIgnoreCase("ALL")||indices.putIfAbsent(projected,index)!=null)throw new IOException("Original chromosome projection collides; no identifier repair");
                if(!projected.equals(chromosome.name())||entry.getValue()!=chromosome.length())throw new IOException("Original .hic header changed a complete reference name, order or length");
                offsets[index]=totalBases;totalBases=Math.addExact(totalBases,entry.getValue());projection.put(entry.getKey(),projected);index++;
            }
            if(indices.containsKey("M")&&indices.containsKey("MT"))throw new IOException("Original Juicer mitochondrial aliases collide across two declared chromosomes; no complete result");
            if(chromosomes.get(0).length()!=totalBases/1000)throw new IOException("Original whole-genome kilobase header differs");
            var zooms=new LinkedHashMap<String,JuicerHic8.Zoom>();var expected=new HashMap<String,Map<Long,Float>>();
            for(var matrix:hic.matrices())for(var zoom:matrix.zooms()){
                if(zooms.putIfAbsent(zoom.key(),zoom)!=null)throw new IOException("Repeated original complete zoom");expected.put(zoom.key(),new HashMap<>());
            }
            if(!zooms.containsKey("0_0_BP_"+Math.max(1,chromosomes.get(0).length()/500)))throw new IOException("Required complete whole-genome source matrix missing");
            long[] pixels={0};long rows=0,qualityExcluded=0,sameFragmentExcluded=0,accepted=0,overhangs=0;
            try(var input=new HicProIo.Lines(contacts,capacity,false,check)){
                String line;while((line=input.next())!=null){
                    check.run();if(++rows>capacity.reads())throw new IOException("Complete deduplicated contact population exceeds capacity");
                    String[] f=line.strip().split("[ \\t]+",-1);if(f.length!=16)throw new IOException("Original Juicer complete long contact rows must retain all16 fields");
                    int strand1=number(f[0]),strand2=number(f[4]);if(strand1!=0&&strand1!=16||strand2!=0&&strand2!=16)throw new IOException("Unexpected original contact strand");
                    Integer first=indices.get(sourceName(f[1])),second=indices.get(sourceName(f[5]));if(first==null||second==null)throw new IOException("Original contact chromosome is absent from complete reference");
                    int position1=number(f[2]),position2=number(f[6]),fragment1=number(f[3]),fragment2=number(f[7]),quality1=number(f[8]),quality2=number(f[11]);
                    if(quality1>255||quality2>255)throw new IOException("Invalid original map quality");
                    if(position1>chromosomes.get(first).length()||position2>chromosomes.get(second).length())overhangs++;
                    if(first.equals(second)&&fragment1==fragment2){sameFragmentExcluded++;continue;}
                    if(Math.min(quality1,quality2)<minimumMapq){qualityExcluded++;continue;}accepted++;
                    int a=first,b=second,x=position1,y=position2,fx=fragment1,fy=fragment2;
                    if(a>b){int t=a;a=b;b=t;t=x;x=y;y=t;t=fx;fx=fy;fy=t;}
                    for(int bin:header.basePairResolutions())add(expected,a+"_"+b+"_BP_"+bin,x/bin,y/bin,a==b,pixels,capacity);
                    for(int bin:header.fragmentResolutions())add(expected,a+"_"+b+"_FRAG_"+bin,fx/bin,fy/bin,a==b,pixels,capacity);
                    int wholeBin=Math.max(1,chromosomes.get(0).length()/500);
                    int gx=Math.toIntExact((offsets[first]+position1)/1000),gy=Math.toIntExact((offsets[second]+position2)/1000);
                    add(expected,"0_0_BP_"+wholeBin,gx/wholeBin,gy/wholeBin,true,pixels,capacity);
                }
            }
            long decoded=0,missingCells=0;long[] codecs=new long[4];var active=new HashSet<String>();
            for(var entry:zooms.entrySet()){
                check.run();var zoom=entry.getValue();var cells=expected.remove(entry.getKey());
                var census=hic.visitRecords(zoom,(x,y,bits)->{
                    check.run();Float count=cells.remove(cell(x,y));float value=Float.intBitsToFloat(bits);
                    if(!Float.isFinite(value)||value<=0||count==null||Float.floatToRawIntBits(count)!=bits)throw new IOException("Complete raw source/native pixel differs: "+zoom.key()+" "+x+","+y);
                    if(zoom.chromosome1()>0){active.add(zoom.chromosome1()+"_"+zoom.unit()+"_"+zoom.binSize());active.add(zoom.chromosome2()+"_"+zoom.unit()+"_"+zoom.binSize());}
                });
                if(!cells.isEmpty())throw new IOException("Original .hic omitted reaggregated complete contact cells: "+zoom.key());
                decoded=Math.addExact(decoded,census.records());if(decoded>capacity.pixels())throw new IOException("Complete decoded raw map exceeds total pixel capacity");
                missingCells+=census.denseMissingCells();codecs[0]+=census.sparseShortBlocks();codecs[1]+=census.sparseFloatBlocks();codecs[2]+=census.denseShortBlocks();codecs[3]+=census.denseFloatBlocks();
            }
            if(!expected.isEmpty())throw new IOException("Unvisited original raw grids");
            var normalizationRows=new ArrayList<Map<String,Object>>();var available=new HashSet<String>();long normalizedValues=0,invalidValues=0;
            for(var vector:hic.normalizations()){
                check.run();long nan=0,positive=0,zero=0,negative=0,infinite=0;
                for(long bits:hic.readNormalizationBits(vector)){
                    check.run();double value=Double.longBitsToDouble(bits);normalizedValues++;
                    if(Double.isNaN(value))nan++;else if(Double.isInfinite(value))infinite++;else if(value>0)positive++;else if(value==0)zero++;else negative++;
                }
                if(positive>0&&infinite==0&&negative==0)available.add(vector.key());invalidValues+=infinite+negative;
                var row=new LinkedHashMap<String,Object>();row.put("key",vector.key());row.put("nan",nan);row.put("positive_finite",positive);row.put("zero",zero);row.put("negative",negative);row.put("infinite",infinite);row.put("available_positive_source_values",positive>0&&infinite==0&&negative==0);normalizationRows.add(row);
            }
            var unavailable=new TreeSet<String>();
            for(String grid:active)for(String type:NORMALIZATIONS)if(!available.contains(type+"_"+grid))unavailable.add(type+"_"+grid);
            long expectedValues=0,expectedInfinite=0;
            for(var vector:hic.expectedValues()){
                for(long bits:hic.readExpectedBits(vector)){check.run();expectedValues++;if(Double.isInfinite(Double.longBitsToDouble(bits)))expectedInfinite++;}
                for(long bits:vector.chromosomeFactorBits().values())if(Double.isInfinite(Double.longBitsToDouble(bits)))expectedInfinite++;
            }
            writeJson(reports.resolve("normalizations.json"),Map.of("indexed_vectors",normalizationRows,"required_missing_or_unavailable_on_active_grids",unavailable,"required_types",new TreeSet<>(NORMALIZATIONS),"raw_values_changed_or_imputed",false,"native_fit_performed",false));
            var result=new LinkedHashMap<String,Object>();result.put("original_genome_id",header.genomeId());result.put("source_software",header.attributes().getOrDefault("software",""));result.put("base_pair_resolutions",header.basePairResolutions());result.put("fragment_resolutions",header.fragmentResolutions());result.put("complete_contact_rows",rows);result.put("accepted_rows",accepted);result.put("same_fragment_rows_excluded_by_original_pre",sameFragmentExcluded);result.put("quality_rows_excluded_by_original_pre",qualityExcluded);result.put("minimum_mapq",minimumMapq);result.put("source_coordinate_overhang_rows_preserved",overhangs);result.put("whole_reference_bases",totalBases);result.put("original_chromosome_projection",projection);result.put("matrices",hic.matrices().size());result.put("zooms",zooms.size());result.put("all_raw_cells_bitwise_reaggregated",decoded);result.put("source_dense_missing_markers",missingCells);result.put("codecs_sparse_short_float_dense_short_float",codecs);result.put("normalization_values",normalizedValues);result.put("expected_values",expectedValues);result.put("unavailable_required_normalizations",unavailable);result.put("invalid_normalization_values",invalidValues);result.put("infinite_expected_values",expectedInfinite);result.put("normalizations_admitted",unavailable.isEmpty()&&invalidValues==0&&expectedInfinite==0);result.put("native_normalization_refit",false);
            if(!contactBefore.equals(pin(contacts,capacity.fileBytes(),check))||!mapBefore.equals(pin(map,capacity.fileBytes(),check)))throw new IOException("Complete original contacts/map changed during audit");
            writeJson(reports.resolve("raw-map-audit.json"),result);return Collections.unmodifiableMap(result);
        }
    }
    private static void add(Map<String,Map<Long,Float>> grids,String key,int x,int y,boolean cis,long[] pixels,HicProRequest.Capacity capacity)throws IOException {
        var cells=grids.get(key);if(cells==null)throw new IOException("Original .hic is missing a complete raw grid: "+key);
        if(cis&&x>y){int t=x;x=y;y=t;}long cell=cell(x,y);Float previous=cells.get(cell);
        if(previous==null){if(++pixels[0]>capacity.pixels())throw new IOException("Complete native raw-map population exceeds capacity; no subset admitted");cells.put(cell,1f);}else cells.put(cell,previous+1f);
    }
}
