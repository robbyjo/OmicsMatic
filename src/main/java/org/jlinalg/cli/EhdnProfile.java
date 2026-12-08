/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import com.google.gson.stream.JsonReader;
import com.google.gson.stream.JsonToken;

/** Reads one sparse feature at a time. Count records precede depth metadata in original merged profiles. */
final class EhdnProfile {
    private EhdnProfile() {}
    interface Consumer {void feature(String motif,String region,Map<String,Double> normalized) throws IOException;}
    static String label(String value) throws IOException {
        if(value.isBlank() || value.chars().anyMatch(c->c=='\t' || c=='\n' || c=='\r'))
            throw new IOException("Invalid empty or multiline profile identifier");
        return value;
    }
    private static Map<String,Double> numbers(JsonReader in) throws IOException {
        Map<String,Double> values=new LinkedHashMap<>();
        in.beginObject();
        while(in.hasNext()) {
            String sample=label(in.nextName());
            if(in.peek()!=JsonToken.NUMBER) throw new IOException("Expected a numeric value for "+sample);
            double value=in.nextDouble();
            if(!Double.isFinite(value) || value<0 || values.put(sample,value)!=null)
                throw new IOException("Invalid or duplicate observation for "+sample);
        }
        in.endObject();
        return values;
    }
    static Map<String,Double> depths(Path profile) throws IOException {
        Map<String,Double> depth=null;
        try(var in=new JsonReader(FollowupSupport.textReader(profile))) {
            in.beginObject();
            while(in.hasNext()) {
                if(!in.nextName().equals("Parameters")) {in.skipValue();continue;}
                in.beginObject();
                while(in.hasNext()) {
                    if(in.nextName().equals("Depths")) {
                        if(depth!=null) throw new IOException("Duplicate Parameters.Depths");
                        depth=numbers(in);
                    } else in.skipValue();
                }
                in.endObject();
            }
            in.endObject();if(in.peek()!=JsonToken.END_DOCUMENT) throw new IOException("Trailing JSON after profile");
        }
        if(depth==null) throw new IOException("Missing Parameters.Depths from original multisample profile");
        return depth;
    }
    private static Map<String,Double> normalized(JsonReader in,Map<String,Double> depths) throws IOException {
        Map<String,Double> values=numbers(in);
        for(var item:values.entrySet()) {
            Double depth=depths.get(item.getKey());
            if(depth==null || !(depth>0)) throw new IOException("Missing or nonpositive depth for sample with read counts: "+item.getKey());
            double normalized=40.0*item.getValue()/depth;
            if(!Double.isFinite(normalized)) throw new IOException("Nonfinite depth-normalized count for "+item.getKey());
            item.setValue(normalized);
        }
        return values;
    }
    static void visit(Path profile,boolean locus,Map<String,Double> depth,Consumer consumer) throws IOException {
        boolean found=false;
        try(var in=new JsonReader(FollowupSupport.textReader(profile))) {
            in.beginObject();
            while(in.hasNext()) {
                if(!in.nextName().equals("Counts")) {in.skipValue();continue;}
                if(found) throw new IOException("Duplicate profile Counts");found=true;
                if(in.peek()==JsonToken.NULL) throw new VariantScoreAnalysis.Unavailable(
                    "The merged file contains Counts:null. EHdn found no repeat evidence to test and the v0.9.0 cohort script cannot read a null count table. Check sample coverage and input profiles; no statistics were computed");
                in.beginObject();
                while(in.hasNext()) {
                    String motif=label(in.nextName());in.beginObject();
                    while(in.hasNext()) {
                        String kind=in.nextName();
                        if(locus && kind.equals("RegionsWithIrrAnchors")) {
                            in.beginObject();
                            while(in.hasNext()) {
                                String region=label(in.nextName());consumer.feature(motif,region,normalized(in,depth));
                            }
                            in.endObject();
                        } else if(!locus && kind.equals("IrrPairCounts")) consumer.feature(motif,null,normalized(in,depth));
                        else in.skipValue();
                    }
                    in.endObject();
                }
                in.endObject();
            }
            in.endObject();
        }
        if(!found) throw new IOException("Missing Counts from original multisample profile");
    }
}
