/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.Path;
import java.util.*;
import java.util.regex.*;
import com.google.gson.*;
import com.google.gson.stream.*;
import static org.jlinalg.cli.ExpansionHunterCli.*;

final class ExpansionHunterJson {
    private ExpansionHunterJson() {}
    private static final Pattern REGION=Pattern.compile("(.+):(\\d+)-(\\d+)");
    private static final Pattern BIN=Pattern.compile("\\s*\\((\\d+),\\s*(\\d+)\\)\\s*");
    private static final Pattern INTERVAL=Pattern.compile("(\\d+)-(\\d+)");
    static String field(JsonObject obj,String key) throws IOException {
        JsonElement item=obj.get(key);
        if(item==null || !item.isJsonPrimitive()) throw new IOException("Missing or invalid "+key);
        String value=item.getAsString();
        if(value.isEmpty() || value.chars().anyMatch(c -> c=='\t' || c=='\n' || c=='\r'))
            throw new IOException("Invalid tabular value for "+key);
        return value;
    }
    // SampleParameters can follow hundreds of megabytes of LocusResults.
    static void read(Path file,ExpansionHunterReview tables) throws IOException {
        String sample=null;
        try(var reader=new JsonReader(FollowupSupport.textReader(file))) {
            reader.beginObject();
            while(reader.hasNext()) {
                if(reader.nextName().equals("SampleParameters")) {
                    if(sample!=null) throw new IOException("Repeated SampleParameters");
                    sample=field(JsonParser.parseReader(reader).getAsJsonObject(),"SampleId");
                } else reader.skipValue();
            }
            reader.endObject();
            if(reader.peek()!=JsonToken.END_DOCUMENT) throw new IOException("Unexpected trailing JSON");
        }
        if(sample==null) throw new IOException("Missing SampleParameters.SampleId");
        tables.samples.add(sample);
        try(var reader=new JsonReader(FollowupSupport.textReader(file))) {
            reader.beginObject();
            boolean seen=false;
            while(reader.hasNext()) {
                if(!reader.nextName().equals("LocusResults")) {reader.skipValue();continue;}
                if(seen) throw new IOException("Repeated LocusResults");
                seen=true;
                reader.beginObject();
                while(reader.hasNext()) {
                    String key=reader.nextName();
                    JsonObject locus=JsonParser.parseReader(reader).getAsJsonObject();
                    String id=field(locus,"LocusId");
                    if(!key.equals(id)) throw new IOException("LocusId mismatch for "+key);
                    if(!locus.has("Variants")) continue;
                    for(var entry:locus.getAsJsonObject("Variants").entrySet()) {
                        JsonObject v=entry.getValue().getAsJsonObject();
                        String variant=field(v,"VariantId");
                        if(!entry.getKey().equals(variant)) throw new IOException("VariantId mismatch for "+entry.getKey());
                        switch(field(v,"VariantType")) {
                            case "Repeat" -> repeat(sample,locus,v,tables);
                            case "SmallVariant" -> small(sample,locus,v,tables);
                            default -> throw new IOException("Unsupported VariantType at "+id+"/"+variant);
                        }
                    }
                }
                reader.endObject();
            }
            reader.endObject();
        }
    }
    private static void small(String sample,JsonObject locus,JsonObject v,ExpansionHunterReview tables) throws IOException {
        String ploidy=field(locus,"AlleleCount");
        String gt=v.has("Genotype")?field(v,"Genotype"):ploidy.equals("1")?".":"./.";
        tables.smallCount++;
        tables.disposition(gt);
        write(tables.smalls,sample,field(locus,"LocusId"),field(v,"VariantId"),field(v,"ReferenceRegion"),
              field(v,"VariantSubtype"),ploidy,field(locus,"Coverage"),field(locus,"ReadLength"),
              count(field(v,"CountOfRefReads"),"CountOfRefReads"),count(field(v,"CountOfAltReads"),"CountOfAltReads"),
              gt,field(v,"StatusOfRefAllele"),field(v,"StatusOfAltAllele"),field(v,"LogLikelihoodRefAllelePresent"),
              field(v,"LogLikelihoodAltAllelePresent"),null,null,null,ExpansionHunterReview.status(gt),null,null,null);
    }
    private static NavigableMap<Long,Long> histogram(String encoded) throws IOException {
        var bins=new TreeMap<Long,Long>();
        if(encoded.equals("()")) return bins;
        Matcher bin=BIN.matcher(encoded);
        int start=0;
        while(start<encoded.length()) {
            bin.region(start,encoded.length());
            if(!bin.lookingAt()) throw new IOException("Invalid read histogram: "+encoded);
            long units=count(bin.group(1),"histogram units"), reads=count(bin.group(2),"reads");
            if(bins.put(units,reads)!=null) throw new IOException("Duplicate histogram units "+units);
            start=bin.end();
            if(start<encoded.length() && (encoded.charAt(start++)!=',' || start==encoded.length()))
                throw new IOException("Invalid read histogram: "+encoded);
        }
        return bins;
    }
    private static long through(NavigableMap<Long,Long> counts,long allele) {
        long total=0; for(long n:counts.headMap(allele,true).values()) total=Math.addExact(total,n);
        return total;
    }
    private static void repeat(String sample,JsonObject locus,JsonObject v,ExpansionHunterReview t) throws IOException {
        String id=field(locus,"LocusId"), variant=field(v,"VariantId"), region=field(v,"ReferenceRegion");
        Matcher loc=REGION.matcher(region);
        if(!loc.matches()) throw new IOException("Invalid repeat coordinates "+region);
        long start=count(loc.group(2),"start"), end=count(loc.group(3),"end");
        if(end<start) throw new IOException("Reversed interval "+region);
        String motif=field(v,"RepeatUnit"), ploidy=field(locus,"AlleleCount");
        long reference=(end-start)/motif.length();
        var evidence=List.of(histogram(field(v,"CountsOfSpanningReads")),histogram(field(v,"CountsOfFlankingReads")),
                             histogram(field(v,"CountsOfInrepeatReads")));
        String[] kinds={"SPANNING","FLANKING","INREPEAT"};
        for(int i=0;i<kinds.length;i++) for(var bin:evidence.get(i).entrySet())
            write(t.histograms,sample,id,variant,kinds[i],bin.getKey(),bin.getValue());
        String missing=ploidy.equals("1")?".":"./.";
        String[] fields={missing,missing,missing,missing,missing,missing,"."};
        if(v.has("Genotype")!=v.has("GenotypeConfidenceInterval"))
            throw new IOException("Incomplete genotype and confidence interval at "+variant);
        if(v.has("Genotype")) {
            String[] copies=field(v,"Genotype").split("/",-1), ci=field(v,"GenotypeConfidenceInterval").split("/",-1);
            if(copies.length!=ci.length || copies.length<1 || copies.length>2 || copies.length!=count(ploidy,"ploidy"))
                throw new IOException("Invalid repeat allele count at "+variant);
            var rows=new ArrayDeque<String[]>();
            var alternate=new LinkedHashMap<Long,Integer>();
            for(int i=0;i<copies.length;i++) {
                long a=count(copies[i],"repeat copies");
                var bounds=INTERVAL.matcher(ci[i]);
                if(!bounds.matches() || count(bounds.group(1),"lower bound")>count(bounds.group(2),"upper bound"))
                    throw new IOException("Invalid repeat interval at "+variant);
                long spanning=evidence.get(0).getOrDefault(a,0L);
                String source=spanning!=0?kinds[0]:evidence.get(1).getOrDefault(a,0L)!=0?kinds[1]:kinds[2];
                int index=a==reference?0:alternate.computeIfAbsent(a,k->alternate.size()+1);
                String[] row={String.valueOf(index),copies[i],ci[i],source,String.valueOf(spanning),
                              String.valueOf(through(evidence.get(1),a)),String.valueOf(through(evidence.get(2),a))};
                if(a==reference) rows.addFirst(row); else rows.addLast(row);
            }
            for(int i=0;i<fields.length;i++) {
                StringJoiner joined=new StringJoiner("/");
                for(String[] row:rows) joined.add(row[i]);
                fields[i]=joined.toString();
            }
        }
        t.repeatCount++; t.disposition(fields[0]);
        write(t.repeats,sample,id,variant,loc.group(1),start,end,motif,reference,ploidy,fields[0],fields[1],fields[2],
              fields[3],fields[4],fields[5],fields[6],field(locus,"Coverage"),null,ExpansionHunterReview.status(fields[0]));
    }
}
