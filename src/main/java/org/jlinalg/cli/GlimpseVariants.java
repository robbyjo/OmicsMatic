/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.tribble.readers.LineIterator;
import htsjdk.variant.vcf.VCFCodec;
import htsjdk.variant.vcf.VCFHeader;
import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import static org.jlinalg.cli.NextflowFiles.*;

/** Complete original BCF/CSI or BGZF-VCF/TBI/CSI rows; no conversion or input editing. */
final class GlimpseVariants {
    private GlimpseVariants() { }
    record Header(List<String> samples,Set<String> declaredContigs,Map<String,Long> contigLengths) {
        Header { samples=List.copyOf(samples);declaredContigs=Set.copyOf(declaredContigs);contigLengths=Map.copyOf(contigLengths); }
    }
    record Genotypes(int width,int samples,int[] codes) { }
    record Report(long records,int samples,Pin original,Pin originalIndex,boolean complete) { }
    interface Visitor {
        void header(Header header)throws IOException;
        void row(Row row)throws IOException;
    }
    static final class Row {
        final long ordinal;final String contig,reference;final int position,referenceLength;final List<String> alternates;
        private final ShapeitBcf.Row bcf;private final String[] vcf;private final List<String> formats;private final int samples;
        Row(ShapeitBcf.Row bcf,int samples) {
            this.bcf=bcf;vcf=null;this.samples=samples;ordinal=bcf.ordinal();contig=bcf.contig();position=bcf.position();reference=bcf.reference();
            referenceLength=bcf.referenceLength();alternates=bcf.alternates();formats=bcf.formats().stream().map(ShapeitBcf.Field::name).toList();
        }
        Row(long ordinal,String[] vcf,int samples,int end)throws IOException {
            this.ordinal=ordinal;this.vcf=vcf;bcf=null;this.samples=samples;contig=vcf[0];position=Integer.parseInt(vcf[1]);reference=vcf[3];
            referenceLength=Math.addExact(Math.subtractExact(end,position),1);alternates=vcf[4].equals(".")?List.of():List.of(vcf[4].split(",",-1));
            formats=samples==0?List.of():List.of(vcf[8].split(":",-1));
            if(new HashSet<>(formats).size()!=formats.size()||formats.stream().anyMatch(String::isEmpty))throw new IOException("Duplicate or empty original VCF FORMAT name");
        }
        private String cell(String name,int sample)throws IOException {
            if(sample<0||sample>=samples)throw new IOException("Sample is outside original complete VCF population");
            int column=formats.indexOf(name);if(column<0)return null;
            String value=vcf[9+sample];int first=0,current=0;
            for(int at=0;at<=value.length();at++)if(at==value.length()||value.charAt(at)==':') {
                if(current++==column)return value.substring(first,at);first=at+1;
            }
            return "."; // VCF omitted trailing FORMAT values are missing; original bytes are untouched.
        }
        boolean hasFormat(String name) { return formats.contains(name); }
        Genotypes genotypes()throws IOException {
            if(bcf!=null) { var gt=bcf.format("GT");if(gt==null)return null;return new Genotypes(gt.width(),samples,gt.integers()); }
            if(!hasFormat("GT"))return null;
            var calls=new ArrayList<int[]>(samples);int width=0;
            for(int s=0;s<samples;s++) {
                String token=cell("GT",s);if(token==null||token.isEmpty())throw new IOException("Empty original VCF GT");
                String[] parts=token.split("[/|]",-1);if(parts.length>64)throw new IOException("Original GT width exceeds native capacity");
                int[] values=new int[parts.length];int at=0;
                for(int i=0;i<parts.length;i++) {
                    boolean phased=i>0&&token.charAt(at-1)=='|';String part=parts[i];int allele;
                    try { if(part.equals("."))allele=-1;else { if(!part.matches("[0-9]+"))throw new NumberFormatException("Invalid GT allele");allele=Integer.parseInt(part); } }
                    catch(NumberFormatException invalid) { throw new IOException("Invalid original VCF GT allele",invalid); }
                    if(allele>alternates.size())throw new IOException("Original GT exceeds its declared ALT population");values[i]=Math.addExact(Math.multiplyExact(allele+1,2),phased?1:0);at+=part.length()+1;
                }
                width=Math.max(width,parts.length);calls.add(values);
            }
            int[] codes=new int[Math.multiplyExact(width,samples)];Arrays.fill(codes,ShapeitBcf.VECTOR_END);
            for(int s=0;s<samples;s++)System.arraycopy(calls.get(s),0,codes,s*width,calls.get(s).length);return new Genotypes(width,samples,codes);
        }
        int[] integerInfo(String name)throws IOException {
            if(bcf!=null) { var field=bcf.info().get(name);return field==null?null:field.integers(); }
            String value=null;
            for(String field:vcf[7].split(";",-1))if(field.startsWith(name+"=")) { if(value!=null)throw new IOException("Duplicate original VCF INFO/"+name);value=field.substring(name.length()+1); }
            if(value==null)return null;String[] parts=value.split(",",-1);int[] result=new int[parts.length];
            for(int i=0;i<parts.length;i++)try { result[i]=parts[i].equals(".")?ShapeitBcf.MISSING:Integer.parseInt(parts[i]); }
            catch(NumberFormatException invalid) { throw new IOException("Original VCF INFO/"+name+" is not Int32",invalid); }return result;
        }
        /** Original PL integers or original GL Float32 bits, including explicit missing values. */
        int[] likelihood(String name,int sample)throws IOException {
            if(!Set.of("PL","GL").contains(name))throw new IOException("Require original PL or GL field");
            if(bcf!=null) { var field=bcf.format(name);return field==null?null:name.equals("PL")?field.cellIntegers(sample):field.cellFloatBits(sample); }
            String value=cell(name,sample);if(value==null)return null;String[] parts=value.split(",",-1);int[] result=new int[parts.length];
            for(int i=0;i<parts.length;i++) {
                if(parts[i].equals(".")) { result[i]=name.equals("PL")?ShapeitBcf.MISSING:0x7f800001;continue; }
                try {
                    if(name.equals("PL"))result[i]=Integer.parseInt(parts[i]);
                    else {
                        String lower=parts[i].toLowerCase(Locale.ROOT);
                        float number=switch(lower) { case "nan","+nan","-nan"->Float.NaN;case "inf","infinity","+inf","+infinity"->Float.POSITIVE_INFINITY;case "-inf","-infinity"->Float.NEGATIVE_INFINITY;default->Float.parseFloat(parts[i]); };
                        result[i]=Float.floatToRawIntBits(number);
                    }
                } catch(NumberFormatException invalid) { throw new IOException("Invalid original VCF "+name+" numeric token",invalid); }
            }
            return result;
        }
    }
    static GlimpseCsi.Limits indexLimits(GlimpseRequest.Limits l) {
        return new GlimpseCsi.Limits(l.fileBytes(),l.decodedBytes(),l.retainedBytes(),100000,4000000,16000000,l.variants(),Math.multiplyExact(l.headerCharacters(),4),Math.min(Integer.MAX_VALUE,l.retainedBytes()/64));
    }
    static ShapeitBcf.Limits rawLimits(GlimpseRequest.Limits l) {
        return new ShapeitBcf.Limits(l.samples(),l.variants(),l.genotypeCells(),l.fileBytes(),l.decodedBytes(),l.retainedBytes(),100000,l.headerCharacters(),l.lineCharacters(),32767,255,64,Math.max(1,l.retainedBytes()/64));
    }
    private static VCFHeader header(List<String> lines) {
        var codec=new VCFCodec();codec.disableOnTheFlyModifications();return (VCFHeader)codec.readActualHeader(new LineIterator() {
            int at;
            @Override public boolean hasNext() { return at<lines.size(); }
            @Override public String peek() { if(!hasNext())throw new NoSuchElementException();return lines.get(at); }
            @Override public String next() { String value=peek();at++;return value; }
        });
    }
    private static Header summary(VCFHeader header)throws IOException {
        var contigs=new HashSet<String>();var lengths=new HashMap<String,Long>();
        for(var sequence:header.getContigLines()) {
            contigs.add(sequence.getID());String raw=sequence.getGenericFields().get("length");
            if(raw!=null)try { lengths.put(sequence.getID(),Long.parseLong(raw)); }
            catch(NumberFormatException invalid) { throw new IOException("Original contig length is not an exact signed integer",invalid); }
        }
        return new Header(header.getGenotypeSamples(),contigs,lengths);
    }
    static Report read(GlimpseRequest.Variants source,GlimpseRequest.Limits limits,Visitor visitor,Runnable check)throws IOException {
        var index=indexLimits(limits);long rows=0;int samples;
        Identity original=identity(source.file(),limits.fileBytes(),check),originalIndex=identity(source.index(),limits.fileBytes(),check);
        try {
            if(source.format().equals("BCF2_2")) {
                try(var stream=new GlimpseBcfStream(source.file(),source.index(),rawLimits(limits),index,check)) {
                    var header=stream.header();samples=header.samples().size();visitor.header(summary(header(header.rawText().lines().toList())));
                    for(ShapeitBcf.Row row;(row=stream.next())!=null;) {
                        rows++;if(samples>0&&rows>limits.genotypeCells()/samples)throw new IOException("Whole original variant sample-cell capacity exceeded; no prefix admitted");
                        visitor.row(new Row(row,samples));
                    }stream.finish();
                }
            } else {
                var audit=new GlimpseVcfIndex.Audit(source.file(),source.index(),source.indexFormat(),index,check);
                try(var lines=new GlimpseBgzfLines(source.file(),limits.decodedBytes(),limits.lineCharacters(),limits.retainedBytes(),check)) {
                    var headers=new ArrayList<String>();GlimpseBgzfLines.Line line;long headerCharacters=0;boolean columns=false;
                    while((line=lines.next())!=null) {
                        check.run();if(!line.text().startsWith("#")||headers.size()>=100000||(headerCharacters+=line.text().length()+1)>limits.headerCharacters())throw new IOException("Original VCF header is missing or exceeds capacity");
                        headers.add(line.text());if(line.text().startsWith("#CHROM\t")) { columns=true;break; }
                    }
                    if(!columns)throw new IOException("Original complete VCF sample header missing");
                    var codec=new VCFCodec();codec.disableOnTheFlyModifications();
                    VCFHeader header=(VCFHeader)codec.readActualHeader(new LineIterator() {
                        int at;
                        @Override public boolean hasNext() { return at<headers.size(); }
                        @Override public String peek() { if(!hasNext())throw new NoSuchElementException();return headers.get(at); }
                        @Override public String next() { String text=peek();at++;return text; }
                    });
                    samples=header.getNGenotypeSamples();if(samples>limits.samples())throw new IOException("Original VCF sample capacity exceeded");
                    visitor.header(summary(header));
                    while((line=lines.next())!=null) {
                        check.run();if(line.text().isEmpty()||line.text().startsWith("#")||++rows>limits.variants())throw new IOException("Invalid or excessive complete VCF body; no prefix admitted");
                        if(samples>0&&rows>limits.genotypeCells()/samples)throw new IOException("Whole original VCF sample-cell capacity exceeded; no prefix admitted");
                        if((long)line.text().length()*16>limits.retainedBytes()||(long)line.text().length()*16>Runtime.getRuntime().maxMemory()/3)throw new IOException("Complete original VCF row needs more retained capacity/heap");
                        String[] fields=line.text().split("\t",-1);
                        if(fields.length!=(samples==0?8:9+samples))throw new IOException("Original VCF complete sample-column population differs");
                        var record=codec.decode(line.text());if(record==null)throw new IOException("Original VCF body is not a variant record");
                        audit.line(line);visitor.row(new Row(rows,fields,samples,record.getEnd()));
                    }
                    audit.finish(lines);
                }
            }
        } catch(java.util.concurrent.CancellationException cancelled) { throw cancelled; }
        catch(RuntimeException invalid) { throw new IOException("Whole original GLIMPSE variant/index preflight failed",invalid); }
        if(!original.equals(identity(source.file(),limits.fileBytes(),check))||!originalIndex.equals(identity(source.index(),limits.fileBytes(),check)))throw new IOException("Original variant/index changed before whole-file admission");
        return new Report(rows,samples,original.pin(),originalIndex.pin(),true);
    }
}
