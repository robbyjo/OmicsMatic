/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.Path;
import java.util.*;
import static org.jlinalg.cli.ExpansionHunterCli.*;

final class ExpansionHunterVcf {
    private ExpansionHunterVcf() {}
    private static String required(Map<String,String> fields,String name) throws IOException {
        String value=fields.get(name);
        if(value==null || value.isEmpty()) throw new IOException("Missing ExpansionHunter field "+name);
        return value;
    }
    static void read(Path path,ExpansionHunterReview tables) throws IOException {
        List<String> samples=null;
        try(var in=FollowupSupport.textReader(path)) {
            String line;
            while((line=in.readLine())!=null) {
                if(line.startsWith("##")) continue;
                String[] f=line.split("\t",-1);
                if(line.startsWith("#CHROM\t")) {
                    if(samples!=null || f.length<10 || !f[8].equals("FORMAT")) throw new IOException("Invalid VCF header");
                    samples=Arrays.asList(f).subList(9,f.length);
                    if(samples.contains("") || new HashSet<>(samples).size()!=samples.size()) throw new IOException("Invalid VCF sample names");
                    tables.samples.addAll(samples); continue;
                }
                if(line.isBlank()) continue;
                if(samples==null || f.length!=9+samples.size()) throw new IOException("VCF header or record width is invalid");
                long pos=count(f[1],"VCF POS");
                if(pos<1) throw new IOException("VCF POS must be positive");
                Map<String,String> info=new HashMap<>();
                for(String entry:f[7].split(";")) {
                    int eq=entry.indexOf('=');
                    if(eq>=0 && info.put(entry.substring(0,eq),entry.substring(eq+1))!=null)
                        throw new IOException("Duplicate INFO field at "+f[0]+":"+pos);
                }
                String id=info.getOrDefault("VARID",info.get("REPID"));
                if(id==null || id.isEmpty()) throw new IOException("Expected ExpansionHunter VARID or REPID at "+f[0]+":"+pos);
                String[] names=f[8].split(":",-1);
                if(new HashSet<>(Arrays.asList(names)).size()!=names.length) throw new IOException("Duplicate VCF FORMAT field");
                for(int i=0;i<samples.size();i++) {
                    String[] values=f[9+i].split(":",-1);
                    if(values.length>names.length) throw new IOException("Too many sample fields at "+id);
                    var format=new HashMap<String,String>();
                    for(int j=0;j<names.length;j++) format.put(names[j],j<values.length?values[j]:".");
                    String gt=required(format,"GT"), coverage=required(format,"LC"), sample=samples.get(i);
                    String status=ExpansionHunterReview.status(gt);
                    tables.disposition(gt);
                    if(info.containsKey("RU")) {
                        long end=count(required(info,"END"),"END");
                        if(end<pos) throw new IOException("Reversed repeat interval at "+id);
                        write(tables.repeats,sample,null,id,f[0],pos,end,required(info,"RU"),count(required(info,"REF"),"reference copies"),null,
                              gt,required(format,"REPCN"),required(format,"REPCI"),required(format,"SO"),
                              required(format,"ADSP"),required(format,"ADFL"),required(format,"ADIR"),coverage,f[6],status);
                        tables.repeatCount++;
                    } else {
                        String depths=required(format,"AD");
                        String[] ad=depths.equals(".")?new String[]{".","."}:depths.split(",",-1);
                        if(ad.length!=2) throw new IOException("Expected REF,ALT depths for "+id);
                        for(String a:ad) if(!a.equals(".")) count(a,"allele depth");
                        write(tables.smalls,sample,null,id,null,null,null,coverage,null,ad[0],ad[1],gt,null,null,null,null,
                              f[6],format.get("DST"),format.get("RPL"),status,pos,f[3],f[4]);
                        tables.smallCount++;
                    }
                }
            }
        }
        if(samples==null) throw new IOException("Missing VCF #CHROM header");
    }
}
