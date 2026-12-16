/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

/** Preserve native field order, repeated features and explicit missing tokens. */
final class CbioportalTables {
    private CbioportalTables() {}
    static boolean supported(String type,String datatype) {
        return ("MUTATION_EXTENDED".equals(type)&&"MAF".equals(datatype)) ||
                (Set.of("MRNA_EXPRESSION","COPY_NUMBER_ALTERATION","METHYLATION","PROTEIN_LEVEL",
                        "MICRO_RNA_EXPRESSION").contains(type) &&
                Set.of("CONTINUOUS","DISCRETE","Z-SCORE","LOG2-VALUE").contains(datatype));
    }
    static String header(BufferedReader in,Path input) throws IOException {
        String line;
        while((line=in.readLine())!=null) {
            if(line.startsWith("\uFEFF")) line=line.substring(1);
            if(!line.isBlank()&&!line.startsWith("#")) return line;
        }
        throw new IOException("No TSV header in "+input.getFileName());
    }
    static void clinical(Path input,Path output,boolean sample,Map<String,String> sampleIds) throws IOException {
        try(var in=FollowupSupport.textReader(input);var out=Files.newBufferedWriter(output)) {
            String header=header(in,input);var fields=Arrays.asList(header.split("\t",-1));
            int patient=fields.indexOf("PATIENT_ID"),specimen=fields.indexOf("SAMPLE_ID");
            if(patient<0||(sample&&specimen<0)) throw new IOException("Missing clinical identifier columns in "+input.getFileName());
            var patients=new HashSet<String>();
            out.write(header);out.write('\n');
            String line;
            while((line=in.readLine())!=null) {
                if(line.isBlank()) continue;
                var values=line.split("\t",-1);
                if(values.length!=fields.size()) throw new IOException("Inconsistent clinical TSV width in "+input.getFileName());
                String pid=values[patient];
                if(pid.isBlank()) throw new IOException("Empty clinical patient identifier");
                if(sample) {
                    String sid=values[specimen];
                    if(sid.isBlank()||sampleIds.putIfAbsent(sid,pid)!=null) throw new IOException("Empty or repeated clinical sample identifier: "+sid);
                } else if(!patients.add(pid)) throw new IOException("Repeated clinical patient identifier: "+pid);
                out.write(line);out.write('\n');
            }
        }
    }
    static long[] profile(Path input,Path output,Map<String,Long> geneCounts) throws IOException {
        try(var in=FollowupSupport.textReader(input);var out=Files.newBufferedWriter(output)) {
            String header=header(in,input);String[] fields=header.split("\t",-1);
            int hugo=-1,entrez=-1;
            for(int i=0;i<fields.length;i++) {
                if(fields[i].equalsIgnoreCase("Hugo_Symbol")) hugo=i;
                if(fields[i].equalsIgnoreCase("Entrez_Gene_Id")) entrez=i;
            }
            if(hugo<0&&entrez<0) throw new IOException("Missing Hugo_Symbol and Entrez_Gene_Id in "+input.getFileName()+". Select a gene-based profile");
            out.write(header);out.write('\n');
            long total=0,written=0;String line;
            while((line=in.readLine())!=null) {
                if(line.isBlank()||line.startsWith("#")) continue;
                total++;
                int column=0,start=0;
                String symbol=null,id=null;
                for(int tab=line.indexOf('\t');;tab=line.indexOf('\t',start)) {
                    if(column==hugo||column==entrez) {
                        String value=line.substring(start,tab<0?line.length():tab);
                        if(column==hugo) symbol=value;else id=value;
                    }
                    if(tab<0) break;
                    column++;start=tab+1;
                }
                if(column+1!=fields.length) throw new IOException("Inconsistent TSV width at profile row "+total+" in "+input.getFileName());
                boolean match=false;
                if(geneCounts.containsKey(symbol)){geneCounts.compute(symbol,(k,v)->v+1);match=true;}
                if(!Objects.equals(symbol,id)&&geneCounts.containsKey(id)){geneCounts.compute(id,(k,v)->v+1);match=true;}
                if(match||geneCounts.isEmpty()){out.write(line);out.write('\n');written++;}
            }
            return new long[]{total,written};
        }
    }
}
