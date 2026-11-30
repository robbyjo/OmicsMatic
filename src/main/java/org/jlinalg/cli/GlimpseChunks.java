/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import java.util.regex.Pattern;
import static org.jlinalg.cli.NextflowFiles.*;

/** Whole original chunk manifests. This parses source output, not the HMM. */
final class GlimpseChunks {
    private GlimpseChunks() { }
    private static final Pattern REGION=Pattern.compile("([^\\s:]+):([0-9]+)-([0-9]+)");
    private static final Pattern REAL=Pattern.compile("-?(?:[0-9]+(?:\\.[0-9]*)?|\\.[0-9]+)(?:[eE][+-]?[0-9]+)?");
    record Region(String contig,long start,long end) {
        Region {
            if(contig==null||contig.isEmpty()||contig.chars().anyMatch(c->c==':'||Character.isWhitespace(c)||Character.isISOControl(c))
                    ||start<1||end<start)throw new IllegalArgumentException("Invalid literal one-based GLIMPSE region");
        }
        String literal() { return contig+":"+start+"-"+end; }
    }
    record Chunk(long index,String contig,Region input,Region output,List<String> originalMetrics,long variantRows) {
        Chunk { originalMetrics=List.copyOf(originalMetrics); }
    }
    record Plan(String edition,List<Chunk> chunks,long reportedVariantRows) {
        Plan { chunks=List.copyOf(chunks); }
        /** Expected bounds/count must come from the whole declared task, not this file's prefix. */
        void requireCoverage(Region declared,long expectedReportedVariantRows)throws IOException {
            if(expectedReportedVariantRows<1||reportedVariantRows!=expectedReportedVariantRows
                    ||!chunks.get(0).contig.equals(declared.contig)
                    ||chunks.get(0).output.start!=declared.start
                    ||chunks.get(chunks.size()-1).output.end!=declared.end)
                throw new IOException("Original GLIMPSE chunk manifest does not cover the complete declared marker/task population");
        }
    }
    record Limits(int fileBytes,int rows,int lineCharacters) {
        Limits { if(fileBytes<1||fileBytes>=Integer.MAX_VALUE||rows<1||lineCharacters<16)throw new IllegalArgumentException("Invalid complete GLIMPSE chunk capacities"); }
    }
    static Region region(String text)throws IOException {
        var match=REGION.matcher(text);
        if(!match.matches())throw new IOException("Require literal contig:start-end GLIMPSE coordinates; names are not repaired");
        try { return new Region(match.group(1),Long.parseLong(match.group(2)),Long.parseLong(match.group(3))); }
        catch(IllegalArgumentException invalid) { throw new IOException("Invalid/overflowed original GLIMPSE region",invalid); }
    }
    private static long number(String value,long minimum)throws IOException {
        if(!value.matches("[0-9]+"))throw new IOException("Invalid original GLIMPSE integer field");
        try { long n=Long.parseLong(value);if(n<minimum)throw new IOException("Original GLIMPSE integer outside range");return n; }
        catch(NumberFormatException overflow) { throw new IOException("Original GLIMPSE integer capacity exceeded",overflow); }
    }
    static Plan read(Path path,String edition,Limits limits)throws IOException {
        return parse(utf8(bytes(path,limits.fileBytes)),edition,limits);
    }
    static Plan parse(String text,String edition,Limits limits)throws IOException {
        boolean one;
        if(edition.equals("1.1.1"))one=true;
        else if(edition.equals("2.0.1"))one=false;
        else throw new NextflowProcess.Unavailable("Require a selected original GLIMPSE1.1.1/2.0.1 chunk format");
        if(text.length()>limits.fileBytes)throw new IOException("Complete GLIMPSE chunk text exceeds capacity");
        var rows=new ArrayList<Chunk>();long variants=0;Chunk previous=null;
        int begin=0;
        while(begin<text.length()) {
            int end=text.indexOf('\n',begin);if(end<0)end=text.length();
            String line=text.substring(begin,end);begin=end+1;
            if(line.endsWith("\r"))line=line.substring(0,line.length()-1);
            if(line.length()>limits.lineCharacters||line.isEmpty()||line.chars().anyMatch(c->c!='\t'&&Character.isISOControl(c)))
                throw new IOException("Blank, invalid or oversized original GLIMPSE chunk row");
            if(rows.size()==limits.rows)throw new IOException("Complete GLIMPSE chunk cohort exceeds capacity; no prefix admitted");
            String[] fields=line.split("\t",-1);
            if(fields.length!=(one?6:8))throw new IOException("Original GLIMPSE edition-specific chunk columns differ");
            long index=number(fields[0],0);Region input=region(fields[2]),output=region(fields[3]);
            if(index!=rows.size()||!fields[1].equals(input.contig)||!fields[1].equals(output.contig)
                    ||input.start>output.start||input.end<output.end)
                throw new IOException("Original GLIMPSE chunk index, literal contig or buffer containment differs");
            if(one&&(input.end>Integer.MAX_VALUE||output.end>Integer.MAX_VALUE))
                throw new IOException("GLIMPSE1 original integer coordinates exceeded");
            if(previous!=null&&(!previous.contig.equals(fields[1])||previous.output.end>=output.start
                    ||(!one&&previous.output.end!=output.start-1)))
                throw new IOException("Original GLIMPSE chunk ordering/overlap differs; GLIMPSE2 cores must be adjacent");
            long count;
            if(one) {
                if(number(fields[4],1)!=output.end-output.start+1)
                    throw new IOException("Original GLIMPSE1 inclusive marker-window length differs");
                count=number(fields[5],1);
            } else {
                if(!REAL.matcher(fields[4]).matches())throw new IOException("Invalid original GLIMPSE2 centimorgan field");
                double cm;
                try { cm=Double.parseDouble(fields[4]); }
                catch(NumberFormatException invalid) { throw new IOException("Invalid GLIMPSE2 centimorgan value",invalid); }
                if(!Double.isFinite(cm)||cm<0)throw new IOException("Nonfinite or negative original GLIMPSE2 centimorgan span");
                // These source metrics describe the marker window before the
                // midpoint/whole-contig boundary adjustment. Preserve them;
                // recomputing from output coordinates changes source behavior.
                number(fields[5],0);count=number(fields[6],1);number(fields[7],0);
            }
            try { variants=Math.addExact(variants,count); }
            catch(ArithmeticException overflow) { throw new IOException("Complete original GLIMPSE marker count overflow",overflow); }
            var chunk=new Chunk(index,fields[1],input,output,Arrays.asList(fields).subList(4,fields.length),count);
            rows.add(chunk);previous=chunk;
        }
        if(rows.isEmpty())throw new IOException("Original GLIMPSE returned no complete chunk population");
        return new Plan(edition,rows,variants);
    }
}
