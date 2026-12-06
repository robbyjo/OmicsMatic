/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.*;
import com.google.gson.stream.JsonReader;
import htsjdk.tribble.readers.TabixReader;
import java.io.*;
import java.nio.file.*;
import java.util.*;

/** Projects a browser viewport onto the paired sequence in a WashU genomealign track. */
final class WashuAlignment {
    private WashuAlignment() {}

    static Map<String,Object> run(Map<String,String> opts,Path products) throws IOException {
        String primary=WashuRegion.genome(FollowupSupport.required(opts,"genome"));
        String secondary=WashuRegion.genome(FollowupSupport.required(opts,"query-genome"));
        WashuRegion region=WashuRegion.parse(FollowupSupport.required(opts,"region"));
        int width=FollowupSupport.integer(opts,"width",1000,1,Integer.MAX_VALUE);
        String mode=opts.getOrDefault("mode","auto");
        if(!Set.of("rough","fine","auto").contains(mode)) throw new IOException("Choose --mode auto, rough or fine");
        boolean fine=mode.equals("auto") ? (region.end()-region.start())/(double)width<10 : mode.equals("fine");
        Path path=WashuCli.file(opts,"alignment"),index=Path.of(path+".tbi");
        boolean indexed=Files.isRegularFile(index);
        String indexHash=indexed ? FollowupSupport.hash(index) : "";
        Stats stats=new Stats();
        try(var table=Files.newBufferedWriter(products.resolve("alignments.tsv"));
            var sequences=fine ? Files.newBufferedWriter(products.resolve("fine.tsv")) : null) {
            table.write("id\ttarget_chrom\ttarget_start\ttarget_end\tquery_chrom\tquery_start\tquery_end\tquery_strand\tmode\tblock_target_start\tblock_target_end\tblock_query_start\tblock_query_end\n");
            if(fine) sequences.write("id\ttarget_chrom\ttarget_start\ttarget_end\tquery_chrom\tquery_start\tquery_end\tquery_strand\tcolumn_start\tcolumn_end\ttarget_seq\tquery_seq\n");
            if(indexed) {
                try(var reader=new TabixReader(path.toString())) {
                    int tid=reader.chr2tid(region.chrom());
                    var it=tid<0 ? null : reader.query(tid,Math.toIntExact(region.start()),Math.toIntExact(region.end()));
                    if(it!=null) { String line; while((line=it.next())!=null) record(line,region,fine,table,sequences,stats); }
                }
                if(!FollowupSupport.hash(index).equals(indexHash)) throw new IOException("Alignment index changed during the query");
            } else {
                try(var reader=WashuTracks.reader(path)) {
                    String line;
                    for(long n=1;(line=reader.readLine())!=null;n++) if(!WashuTracks.header(line)) {
                        try { record(line,region,fine,table,sequences,stats); }
                        catch(RuntimeException | IOException e) { throw new IOException(path+" line "+n+". "+e.getMessage(),e); }
                    }
                }
            }
        }
        var warnings=new ArrayList<String>();
        if(stats.rows==0) warnings.add("No overlapping alignment blocks. Verify the primary assembly, chromosome and region.");
        if(stats.spanDiscrepancies!=0) warnings.add(stats.spanDiscrepancies+" source blocks have a sequence/base-span discrepancy. The output follows the original sequence-based projection; inspect their declared and observed spans.");
        if(stats.approxOutside!=0) warnings.add(stats.approxOutside+" rough projections extend beyond the source query block. For exact base correspondences select fine mode with a sequence-bearing alignment.");
        var result=new LinkedHashMap<String,Object>();
        result.put("primary_genome",primary);result.put("query_genome",secondary);
        result.put("mode",fine ? "fine" : "rough");result.put("requested_mode",mode);result.put("drawable_width_px",width);
        result.put("alignment_blocks",stats.rows);result.put("access",indexed ? "tabix" : "stream");
        if(indexed) result.put("tbi_sha256",indexHash);
        result.put("warnings",warnings);return result;
    }

    private static final class Stats { long rows,spanDiscrepancies,approxOutside; }

    private static void record(String line,WashuRegion region,boolean fine,Writer table,Writer sequences,Stats stats) throws IOException {
        String[] f=line.split("\t",5);
        if(f.length<3) throw new IOException("Expected BED coordinates");
        if(!f[0].equals(region.chrom())) return;
        long t0=Long.parseLong(f[1]),t1=Long.parseLong(f[2]);
        if(t0<0 || t1<t0) throw new IOException("Invalid primary alignment interval");
        long start=Math.max(region.start(),t0),end=Math.min(region.end(),t1);
        if(end<=start) return;
        if(f.length<4) throw new IOException("Missing genomealign record in BED column four");
        String payload=f[3].strip();
        // WashU's indexed AXT format stores the object members without the outer braces.
        String wrapped=payload.startsWith("{") ? payload : "{"+payload+"}";
        JsonObject obj;
        try(var reader=new JsonReader(new StringReader(wrapped))) {
            reader.setStrictness(Strictness.LENIENT);
            obj=JsonParser.parseReader(reader).getAsJsonObject();
        }
        JsonObject a=obj.getAsJsonObject("genomealign");
        if(a==null) throw new IOException("Track has no genomealign object");
        String id=obj.has("id") ? WashuTracks.field(obj.get("id").getAsString()) : f[0]+":"+t0+"-"+t1;
        String chr=WashuTracks.field(a.get("chr").getAsString()),strand=a.get("strand").getAsString();
        if(!Set.of("+","-").contains(strand)) throw new IOException("Expected + or - query strand for alignment "+id);
        long q0=a.get("start").getAsBigDecimal().longValueExact(),q1=a.get("stop").getAsBigDecimal().longValueExact();
        if(q0<0 || q1<q0) throw new IOException("Invalid secondary interval for "+id);
        long from=start-t0,to=end-t0,qs,qe;boolean minus=strand.equals("-");
        String target="",query="";int first=0,last=0;
        if(fine) {
            if(!a.has("targetseq") || a.get("targetseq").isJsonNull() || !a.has("queryseq") || a.get("queryseq").isJsonNull())
                throw new IOException("No alignment sequences for "+id+". Supply a sequence-bearing genomealign track for fine mode or request approximate rough mode");
            target=WashuTracks.field(a.get("targetseq").getAsString());query=WashuTracks.field(a.get("queryseq").getAsString());
            if(target.isEmpty() || target.length()!=query.length()) throw new IOException("Missing or unequal gapped sequence lengths for "+id);
            long targetBases=0,queryBases=0;first=target.length();last=target.length();
            for(int i=0;i<target.length();i++) {
                if(target.charAt(i)!='-') {
                    if(targetBases==from) first=i;
                    if(targetBases==to) last=i;
                    targetBases++;
                }
                if(query.charAt(i)!='-') queryBases++;
            }
            if(targetBases!=t1-t0 || queryBases!=q1-q0) stats.spanDiscrepancies++;
            long offset=bases(query,0,first),length=bases(query,first,last);
            if(minus) { qe=q1-offset;qs=qe-length; } else { qs=Math.addExact(q0,offset);qe=Math.addExact(qs,length); }
        } else {
            if(minus) { qs=Math.max(0,q1-to);qe=q1-from; }
            else { qs=Math.addExact(q0,from);qe=Math.min(q1,Math.addExact(q0,to)); }
            if(qs<q0 || qe>q1) stats.approxOutside++;
        }
        if(qe<qs) throw new IOException("The original projected interval is inverted for "+id+". Inspect the block coordinates and the requested projection mode");
        String common=id+"\t"+f[0]+"\t"+start+"\t"+end+"\t"+chr+"\t"+qs+"\t"+qe+"\t"+strand;
        table.write(common+"\t"+(fine ? "fine" : "rough")+"\t"+t0+"\t"+t1+"\t"+q0+"\t"+q1+"\n");
        if(fine) sequences.write(common+"\t"+first+"\t"+last+"\t"+target.substring(first,last)+"\t"+query.substring(first,last)+"\n");
        stats.rows++;
    }

    private static long bases(String seq,int start,int end) {
        long count=0;for(int i=start;i<end;i++) if(seq.charAt(i)!='-') count++;
        return count;
    }
}