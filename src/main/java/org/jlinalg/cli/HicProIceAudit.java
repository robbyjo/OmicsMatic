/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.jlinalg.omics.contact.HicProContactAudit;

/** Complete original ICE representation audit. Does not infer convergence from a successful exit. */
final class HicProIceAudit {
    private HicProIceAudit(){ }
    static Map<String,Object> inspect(HicProContactAudit.Matrix raw,Path matrix,Path biasFile,HicProRequest.Capacity capacity,Runnable cancellation)throws IOException{
        // Original iced.load_counts infers its dimension from the largest occupied bin,
        // not the complete BED. Never pad its absent tail or fill filtered NaN biases.
        int dimension=0;for(long key:raw.pixels().keySet())dimension=Math.max(dimension,(int)key+1);
        if(dimension==0)throw new IOException("Original ICE requires a nonempty raw contact population; no synthetic matrix");
        var biases=new double[dimension];int count=0,missing=0;
        try(var lines=new HicProIo.Lines(biasFile,capacity,false,cancellation)){
            String row;while((row=lines.next())!=null){if(count==dimension)throw new IOException("Original ICE has extra bias rows");double value;
                try{value=row.equals("nan")?Double.NaN:Double.parseDouble(row);}catch(NumberFormatException bad){throw new IOException("Malformed original ICE bias",bad);}
                if(Double.isNaN(value)){if(!row.equals("nan"))throw new IOException("Unqualified original ICE NaN spelling; no rewrite");missing++;}
                else if(!Double.isFinite(value)||value<=0)throw new IOException("Invalid original ICE bias domain; no complete normalized result");biases[count++]=value;
            }
        }
        if(count!=dimension)throw new IOException("Original ICE bias population differs from its complete occupied-bin dimension");
        long retained=0,filtered=0;double mass=0;
        try(var lines=new HicProIo.Lines(matrix,capacity,false,cancellation)){
            for(var e:new TreeMap<>(raw.pixels()).entrySet()){
                cancellation.run();int first=(int)(e.getKey()>>>32),second=(int)e.getKey().longValue();double a=biases[first],b=biases[second];
                if(Double.isNaN(a)||Double.isNaN(b)){filtered++;continue;}
                String row=lines.next();if(row==null)throw new IOException("Original ICE omitted a pixel with two finite biases");String[] f=row.split("\t",-1);
                if(f.length!=3||!f[0].equals(Integer.toString(first+1))||!f[1].equals(Integer.toString(second+1))||!f[2].matches("[0-9]+\\.[0-9]{6}"))throw new IOException("Original ICE pixel ID/order or six-decimal representation differs");
                double value=Double.parseDouble(f[2]),expected=e.getValue()/a/b;
                if(!Double.isFinite(expected)||!Double.isFinite(value)||Math.abs(value-expected)>0.000000501+Math.abs(expected)*2e-12)throw new IOException("Original ICE value differs from raw count / original bias product");
                mass+=value;retained++;
            }
            if(lines.next()!=null)throw new IOException("Original ICE has extra/nonraw pixels");
        }
        var result=new LinkedHashMap<String,Object>();result.put("original_bias_rows",dimension);result.put("complete_BED_bins",raw.bins());result.put("source_omitted_tail_bins",raw.bins()-dimension);result.put("original_nan_biases_preserved",missing);result.put("retained_pixels",retained);result.put("filtered_pixels",filtered);result.put("printed_normalized_mass",mass);result.put("all_finite_pixels_match_original_bias_products",true);result.put("independent_ICE_refit",false);result.put("convergence_certified_by_this_audit",false);result.put("normalization_reportable_without_separate_convergence_evidence",false);return result;
    }
}
