/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;
import java.io.*;
import java.util.*;

/** All exposed original scientific settings, rendered into the unchanged original configuration template. */
final class HicProConfiguration {
    private HicProConfiguration(){ }
    static final String INDEX="reference";
    static void shellPath(String value)throws IOException{
        if(!value.matches("/[A-Za-z0-9_./-]+")||value.contains("/../")||value.contains("/./"))throw new NextflowProcess.Unavailable("Original HiC-Pro shell/configuration cannot represent this unchanged absolute path safely: "+value+". Use an explicit permitted physical output/runtime location; no hidden path or biological identifier rewrite");
    }
    private static String value(Long number){return number==null?"":number.toString();}
    private static String bool(boolean value){return value?"1":"0";}
    static Map<String,String> overrides(HicProRequest.Science s,String executionRoot)throws IOException{
        shellPath(executionRoot);var m=new LinkedHashMap<String,String>();
        m.put("N_CPU",Integer.toString(s.cpus()));m.put("SORT_RAM",s.sortRam());m.put("PAIR1_EXT",s.firstExtension());m.put("PAIR2_EXT",s.secondExtension());m.put("MIN_MAPQ",Integer.toString(s.minMapq()));m.put("BOWTIE2_IDX_PATH",executionRoot+"/workspace/reference-index");m.put("REFERENCE_GENOME",INDEX);m.put("BOWTIE2_GLOBAL_OPTIONS",String.join(" ",s.global()));m.put("BOWTIE2_LOCAL_OPTIONS",String.join(" ",s.local()));
        m.put("GENOME_SIZE",executionRoot+"/bundle/inputs/chrom.sizes");m.put("GENOME_FRAGMENT",s.protocol()==HicProRequest.Protocol.RESTRICTION?executionRoot+"/bundle/inputs/fragments.bed":"");m.put("ALLELE_SPECIFIC_SNP","");m.put("CAPTURE_TARGET","");m.put("LIGATION_SITE",s.ligation());m.put("MIN_FRAG_SIZE",value(s.minFragment()));m.put("MAX_FRAG_SIZE",value(s.maxFragment()));m.put("MIN_INSERT_SIZE",value(s.minInsert()));m.put("MAX_INSERT_SIZE",value(s.maxInsert()));m.put("MIN_CIS_DIST",value(s.minCis()));
        m.put("GET_ALL_INTERACTION_CLASSES",bool(s.allClasses()));m.put("GET_PROCESS_SAM",bool(s.processBam()));m.put("RM_SINGLETON",bool(s.removeSingleton()));m.put("RM_MULTI",bool(s.removeMultiple()));m.put("RM_DUP",bool(s.removeDuplicates()));m.put("BIN_SIZE",String.join(" ",s.bins().stream().map(Object::toString).toList()));m.put("MATRIX_FORMAT","upper");m.put("MAX_ITER",Long.toString(s.maxIterations()));m.put("FILTER_LOW_COUNT_PERC",s.lowCount());m.put("FILTER_HIGH_COUNT_PERC",s.highCount());m.put("EPS",s.epsilon());return Collections.unmodifiableMap(m);
    }
    static String render(String original,HicProRequest.Science science,String root)throws IOException{
        var overrides=overrides(science,root);var seen=new HashSet<String>();var out=new StringBuilder();
        for(String line:original.split("\n",-1)){
            if(line.endsWith("\r"))throw new IOException("Packaged original HiC-Pro template newline differs");
            if(!line.stripLeading().startsWith("#")&&line.contains("=")){String key=line.substring(0,line.indexOf('=')).strip();if(overrides.containsKey(key)){if(!seen.add(key))throw new IOException("Repeated original HiC-Pro template key");line=key+" = "+overrides.get(key);}}
            out.append(line).append('\n');
        }
        if(!seen.equals(overrides.keySet()))throw new IOException("Missing scientific setting in the exact original template");
        if(original.endsWith("\n"))out.setLength(out.length()-1);return out.toString();
    }
}
