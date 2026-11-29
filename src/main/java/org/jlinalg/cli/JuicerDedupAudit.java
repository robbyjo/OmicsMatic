/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later
 * Source contract: unmodified Juicer CPU1.6 common/dups.awk, MIT, Aiden Lab2015.
 * Native source-ordered audit; never changes the original duplicate representative.
 */
package org.jlinalg.cli;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.regex.*;

final class JuicerDedupAudit {
    private JuicerDedupAudit(){ }
    private record Row(String raw,String strand1,String chromosome1,long position1,String fragment1,
                       String strand2,String chromosome2,long position2,String fragment2,String readName){ }
    private static final Pattern AWK_NUMBER=Pattern.compile("^[ \\t]*([+-]?(?:[0-9]+(?:\\.[0-9]*)?|\\.[0-9]+)(?:[eE][+-]?[0-9]+)?)");
    private static double numeric(String s)throws IOException {
        var match=AWK_NUMBER.matcher(s);if(!match.find())return 0;
        try{double value=Double.parseDouble(match.group(1));if(!Double.isFinite(value))throw new IOException("Optical duplicate coordinate exceeds qualified finite AWK profile");return value;}catch(NumberFormatException bad){throw new IOException("Unqualified optical coordinate",bad);}
    }
    private static Row row(String line)throws IOException {
        String[] f=line.strip().split("[ \\t]+",-1);if(f.length!=16)throw new IOException("Preserve all16 original Juicer long-row fields");
        try{return new Row(line,f[0],f[1],Long.parseLong(f[2]),f[3],f[4],f[5],Long.parseLong(f[6]),f[7],f[14]);}catch(NumberFormatException invalid){throw new IOException("Invalid original duplicate coordinate",invalid);}
    }
    private static boolean fieldEqual(String a,String b)throws IOException {
        if(a.equals(b))return true;var first=AWK_NUMBER.matcher(a);var second=AWK_NUMBER.matcher(b);
        return first.matches()&&second.matches()&&numeric(a)==numeric(b);
    }
    private static boolean sameGroup(Row a,Row b,int wobble)throws IOException {
        return fieldEqual(a.strand1(),b.strand1())&&fieldEqual(a.chromosome1(),b.chromosome1())&&Math.abs(a.position1()-b.position1())<=wobble&&fieldEqual(a.fragment1(),b.fragment1())&&fieldEqual(a.strand2(),b.strand2())&&fieldEqual(a.chromosome2(),b.chromosome2())&&fieldEqual(a.fragment2(),b.fragment2());
    }
    private static String part(String[] values,int index){return index<values.length?values[index]:"";}
    private static void flush(List<Row> group,HicProIo.Lines unique,HicProIo.Lines duplicates,HicProIo.Lines optical,
                              long[] totals,int wobble,long maximumComparisons,Runnable check)throws IOException {
        int n=group.size();if(n==0)return;var marked=new int[n];var tiles=new String[n];var xs=new double[n];var ys=new double[n];
        for(int i=0;i<n;i++){
            String[] fields=group.get(i).readName().split(":",-1);
            if(fields.length>1){tiles[i]=part(fields,2)+part(fields,3)+part(fields,4);xs[i]=numeric(part(fields,5));ys[i]=numeric(part(fields,6).split("/",-1)[0]);}
            else tiles[i]=Integer.toString(i);
        }
        for(int j=0;j<n;j++)if(marked[j]==0)for(int k=j+1;k<n;k++){
            check.run();if(++totals[3]>maximumComparisons)throw new IOException("Complete native duplicate comparison capacity exceeded; no group subset admitted");
            Row a=group.get(j),b=group.get(k);
            if(Math.abs(a.position1()-b.position1())<=wobble&&Math.abs(a.position2()-b.position2())<=wobble)
                marked[k]=tiles[j].equals(tiles[k])&&Math.abs(xs[j]-xs[k])<50&&Math.abs(ys[j]-ys[k])<50?2:1;
            if(Math.abs(a.position1()-b.position1())>wobble)break;
        }
        for(int i=0;i<n;i++){
            String actual=switch(marked[i]){case 0->unique.next();case 1->duplicates.next();default->optical.next();};
            if(!group.get(i).raw().equals(actual))throw new IOException("Original/native duplicate class, source-ordered representative or full row differs at input row "+(totals[0]+totals[1]+totals[2]));totals[marked[i]]++;
        }
    }
    static Map<String,Object> audit(Path sorted,Path unique,Path duplicates,Path optical,boolean exact,
                                    HicProRequest.Capacity c,Runnable check)throws IOException {
        var before=new LinkedHashMap<Path,NextflowFiles.Pin>();for(Path file:List.of(sorted,unique,duplicates,optical))before.put(file,NextflowFiles.pin(file,c.fileBytes(),check));
        long[] totals=new long[4];int wobble=exact?0:4;var group=new ArrayList<Row>();long rows=0;
        try(var input=new HicProIo.Lines(sorted,c,false,check);var a=new HicProIo.Lines(unique,c,false,check);var b=new HicProIo.Lines(duplicates,c,false,check);var d=new HicProIo.Lines(optical,c,false,check)){
            String line;Row previous=null;
            while((line=input.next())!=null){
                check.run();if(++rows>c.reads())throw new IOException("Complete original pre-deduplication population exceeds capacity");Row next=row(line);
                if(previous!=null&&!sameGroup(next,previous,wobble)){flush(group,a,b,d,totals,wobble,c.pixels(),check);group.clear();}
                group.add(next);previous=next;
            }
            flush(group,a,b,d,totals,wobble,c.pixels(),check);
            if(a.next()!=null||b.next()!=null||d.next()!=null)throw new IOException("Original duplicate-class outputs contain extra rows");
        }
        for(var entry:before.entrySet())if(!entry.getValue().equals(NextflowFiles.pin(entry.getKey(),c.fileBytes(),check)))throw new IOException("Original duplicate evidence changed during native audit");
        return Map.of("complete_source_rows",rows,"unique",totals[0],"PCR_duplicates",totals[1],"optical_duplicates",totals[2],"complete_comparisons",totals[3],"wobble",wobble,"all_original_representatives_and_full_class_rows_checked",true,"no_daisy_chaining",true);
    }
}
