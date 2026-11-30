/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.util.BlockCompressedOutputStream;
import java.io.*;
import java.nio.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.NextflowFiles.*;

/** Source-supported GLIMPSE1 paired GT/GP association, without numerical conversion. */
final class GlimpsePosteriors {
    private GlimpsePosteriors() { }
    record Report(long records,int samples,long missingGpCells,long nonfiniteGpValues,long outsideUnitGpValues,
                  Pin phased,Pin phasedCsi,Pin ligated,Pin ligatedCsi,Pin output,Pin outputCsi,boolean complete) { }
    private record Definition(List<String> attributes,Map<String,String> values) { }
    private record Dictionary(Map<String,Integer> ids,Map<String,Definition> formats,boolean indexed) { }
    private static List<String> attributes(String text)throws IOException {
        var result=new ArrayList<String>();boolean quote=false,escape=false;int start=0;
        for(int i=0;i<text.length();i++) {
            char c=text.charAt(i);
            if(escape)escape=false;
            else if(c=='\\'&&quote)escape=true;
            else if(c=='"')quote=!quote;
            else if(c==','&&!quote) { result.add(text.substring(start,i));start=i+1; }
        }
        if(quote||escape)throw new IOException("Malformed complete BCF header declaration");result.add(text.substring(start));return result;
    }
    private static Dictionary dictionary(String header)throws IOException {
        var ids=new HashMap<String,Integer>();ids.put("PASS",0);var formats=new HashMap<String,Definition>();Boolean indexed=null;int next=1;
        for(String line:header.split("\r?\n"))if(line.startsWith("##FORMAT=<")||line.startsWith("##FILTER=<")||line.startsWith("##INFO=<")) {
            var fields=attributes(line.substring(line.indexOf('<')+1,line.length()-1));var values=new LinkedHashMap<String,String>();
            for(String field:fields) {
                int equals=field.indexOf('=');if(equals<1||values.putIfAbsent(field.substring(0,equals).trim(),field.substring(equals+1).trim())!=null)
                    throw new IOException("Invalid complete BCF dictionary declaration");
            }
            String id=values.get("ID");boolean explicit=values.containsKey("IDX");
            if(indexed!=null&&indexed!=explicit)throw new IOException("Mixed BCF dictionary index modes");indexed=explicit;
            int key;
            try { key=explicit?Integer.parseInt(values.get("IDX")):ids.getOrDefault(id,next); }
            catch(NumberFormatException invalid) { throw new IOException("Invalid literal BCF dictionary index",invalid); }
            if(id==null||key<0)throw new IOException("Invalid BCF field dictionary");
            Integer previous=ids.putIfAbsent(id,key);if(previous==null)next++;
            else if(previous!=key)throw new IOException("Conflicting BCF field dictionary");
            if(line.startsWith("##FORMAT=<")&&formats.putIfAbsent(id,new Definition(List.copyOf(fields),Map.copyOf(values)))!=null)
                throw new IOException("Duplicate BCF FORMAT declaration");
        }
        return new Dictionary(Map.copyOf(ids),Map.copyOf(formats),Boolean.TRUE.equals(indexed));
    }
    private static Definition gp(Dictionary dictionary,boolean required)throws IOException {
        Definition gp=dictionary.formats.get("GP");
        if(gp==null) { if(required)throw new IOException("Complete ligated BCF requires original FORMAT/GP");return null; }
        if(!Set.of("G","3").contains(gp.values.get("Number"))||!"Float".equals(gp.values.get("Type")))
            throw new IOException("Require original GP Number=G or legacy GLIMPSE1 Number=3,Type=Float; preserve the declaration");return gp;
    }
    private static void i32(OutputStream output,int value)throws IOException { for(int i=0;i<4;i++)output.write(value>>>(8*i)&255); }
    private static void field(OutputStream output,int id,ShapeitBcf.Field field)throws IOException {
        output.write(0x13);i32(output,id);
        if(field.width()<15)output.write(field.width()<<4|field.type());
        else { output.write(0xf0|field.type());output.write(0x13);i32(output,field.width()); }
        output.write(field.payload());
    }
    private static ByteBuffer le(byte[] data) { return ByteBuffer.wrap(data).order(ByteOrder.LITTLE_ENDIAN); }
    static Report associate(Path phased,Path phasedCsi,Path ligated,Path ligatedCsi,Path output,Path outputCsi,
                            ShapeitBcf.Limits raw,GlimpseCsi.Limits index,Runnable check)throws IOException {
        if(new HashSet<>(List.of(phased,phasedCsi,ligated,ligatedCsi,output,outputCsi)).size()!=6)
            throw new IOException("Require distinct immutable GLIMPSE sources and new output/index paths");
        directory(output.getParent());directory(outputCsi.getParent());
        if(Files.exists(output,LinkOption.NOFOLLOW_LINKS)||Files.exists(outputCsi,LinkOption.NOFOLLOW_LINKS))throw new IOException("Require new GLIMPSE posterior output paths");
        var paths=List.of(phased,phasedCsi,ligated,ligatedCsi);var identities=new ArrayList<Identity>();
        for(Path path:paths)identities.add(identity(path,index.fileBytes(),check));
        long rows=0,missing=0,nonfinite=0,outside=0;int samples;List<String> sampleNames;
        try(var target=new GlimpseBcfStream(phased,phasedCsi,raw,index,check);var annotations=new GlimpseBcfStream(ligated,ligatedCsi,raw,index,check)) {
            var header=target.header();var source=annotations.header();sampleNames=header.samples();samples=sampleNames.size();
            if(samples==0||!header.samples().equals(source.samples()))throw new IOException("Original phased/ligated sample names or order differ; no inferred rename/reorder");
            Dictionary targetDictionary=dictionary(header.rawText()),sourceDictionary=dictionary(source.rawText());
            Definition originalGp=gp(sourceDictionary,true),targetGp=gp(targetDictionary,false);
            var names=new HashMap<>(targetDictionary.ids);String text=header.rawText();
            if(targetGp==null) {
                int newId=names.containsKey("GP")?names.get("GP"):Math.addExact(Collections.max(names.values()),1);names.put("GP",newId);
                var attrs=new ArrayList<String>();for(String attr:originalGp.attributes)if(!attr.substring(0,attr.indexOf('=')).trim().equals("IDX"))attrs.add(attr);
                if(targetDictionary.indexed)attrs.add("IDX="+newId);
                int at=text.indexOf("#CHROM\t");if(at<0)throw new IOException("Original BCF sample header missing");
                text=text.substring(0,at)+"##FORMAT=<"+String.join(",",attrs)+">\n"+text.substring(at);
            }
            byte[] encoded=(text+'\0').getBytes(StandardCharsets.UTF_8);
            if(encoded.length>index.headerBytes())throw new IOException("Complete annotated BCF header exceeds capacity");
            try(var wire=new GlimpseBcfWire(phased,header,index,check);
                var sink=new BlockCompressedOutputStream(Files.newOutputStream(output,StandardOpenOption.CREATE_NEW),output.toFile())) {
                sink.write(new byte[]{'B','C','F',2,2});i32(sink,encoded.length);sink.write(encoded);
                while(true) {
                    check.run();var row=target.next();var annotation=annotations.next();
                    if(row==null||annotation==null) { if(row!=null||annotation!=null)throw new IOException("Whole original phased/ligated record populations differ; no prefix admitted");break; }
                    if(row.ordinal()!=++rows||annotation.ordinal()!=rows||!row.contig().equals(annotation.contig())||row.position()!=annotation.position()
                            ||row.referenceLength()!=annotation.referenceLength()||!row.reference().equals(annotation.reference())||!row.alternates().equals(annotation.alternates()))
                        throw new IOException("Original phased/ligated ordered alleles differ at record "+rows+"; no matching repair/filter/reorder");
                    var gt=row.format("GT");var posterior=annotation.format("GP");
                    if(gt==null||posterior==null||posterior.type()!=5||gt.cells()!=samples||posterior.cells()!=samples)
                        throw new IOException("Complete phased GT and ligated Float32 GP are required at every original record");
                    for(int s=0;s<samples;s++) {
                        int ploidy=gt.cellIntegers(s).length;int[] values=posterior.cellFloatBits(s);int alleles=1+row.alternates().size();
                        if(ploidy!=1&&ploidy!=2)throw new IOException("Original GLIMPSE paired posterior association requires explicit haploid/diploid GT width");
                        long expected=ploidy==1?alleles:(long)alleles*(alleles+1)/2;
                        if(!(values.length==1&&values[0]==0x7f800001)&&values.length!=expected)
                            throw new IOException("Original GP Number=G dimensions disagree with phased sample ploidy; no vector padding/repair");
                        boolean absent=false;
                        for(int bits:values)if(bits==0x7f800001)absent=true;else {
                            float value=Float.intBitsToFloat(bits);if(!Float.isFinite(value))nonfinite++;
                            else if(value<0||value>1)outside++;
                        }
                        if(absent)missing++;
                    }
                    var fields=new ArrayList<ShapeitBcf.Field>();boolean replaced=false;
                    for(var f:row.formats()) { if(f.name().equals("GP")) { fields.add(posterior);replaced=true; } else fields.add(f); }
                    if(!replaced)fields.add(posterior);
                    if(fields.size()>255||fields.size()>raw.formatFields())throw new IOException("Whole annotated BCF FORMAT capacity exceeded");
                    byte[] shared=wire.frame(row,index.recordBytes()).shared();var dimensions=le(shared);
                    dimensions.putInt(20,samples|(fields.size()<<24));
                    long individualBytes=0;
                    for(var f:fields)individualBytes=Math.addExact(individualBytes,5L+(f.width()<15?1:6)+f.payloadBytes());
                    if(individualBytes>Integer.MAX_VALUE||shared.length+individualBytes>index.recordBytes())throw new IOException("Whole annotated BCF record exceeds capacity");
                    i32(sink,shared.length);i32(sink,(int)individualBytes);sink.write(shared);
                    for(var f:fields) { Integer id=names.get(f.name());if(id==null)throw new IOException("Annotated BCF field dictionary missing");field(sink,id,f); }
                    if(sink.getFilePointer()>>>16>index.fileBytes())throw new IOException("Whole annotated BCF compressed byte capacity exceeded");
                }
                wire.finish();target.finish();annotations.finish();
            }
        } catch(ArithmeticException overflow) { throw new IOException("Complete GLIMPSE posterior association capacity overflow",overflow); }
        GlimpseCsiWriter.build(output,outputCsi,raw,index,check);long verified=0;
        try(var audit=new GlimpseBcfStream(output,outputCsi,raw,index,check)) {
            if(!audit.header().samples().equals(sampleNames))throw new IOException("Annotated BCF sample population changed");
            while(audit.next()!=null)verified++;audit.finish();
        }
        if(verified!=rows)throw new IOException("Complete annotated BCF/CSI population differs");
        for(int i=0;i<paths.size();i++)if(!identity(paths.get(i),index.fileBytes(),check).equals(identities.get(i)))throw new IOException("Original paired BCF/CSI changed before complete admission");
        return new Report(rows,samples,missing,nonfinite,outside,identities.get(0).pin(),identities.get(1).pin(),identities.get(2).pin(),identities.get(3).pin(),
                pin(output,index.fileBytes(),check),pin(outputCsi,index.fileBytes(),check),true);
    }
}
