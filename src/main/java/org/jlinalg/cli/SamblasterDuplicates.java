/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

/** SAMBLASTER 0.1.25 main stream. The packed bin index is part of the observed behavior. */
final class SamblasterDuplicates {
    private static final int DUP=0x400, NON_PRIMARY=0x100|0x800;
    private static final long BIN=1L<<27;
    private final Map<String,Reference> references=new HashMap<>();
    private final Set<String> names=new HashSet<>();
    private final Set<Signature> seen=new HashSet<>();
    private final boolean ignore,accept,remove;
    private final int padding;
    private long totalBases,bins,records,written,previouslyFlagged,duplicateGroups,marked,ignored;
    private long paired,orphan,unmapped,oversize;
    private boolean lastBin;

    private record Reference(int order,int length,long offset) {}
    private record Row(String text,String name,int flag,Reference ref,int start,int end,int length) {
        boolean has(int mask) { return (flag&mask)!=0; }
        boolean mapped() { return !has(4); }
        String marked() {
            int col=name.length()+1;
            return text.substring(0,col)+(flag|DUP)+text.substring(text.indexOf('\t',col));
        }
    }
    private record End(int position,int order,boolean reverse,long offset) {
        long strandBin() { return (offset/BIN)*2+(reverse ? 1 : 0); }
        boolean after(End other) {
            if (position!=other.position) return position>other.position;
            if (order!=other.order) return order>other.order;
            return reverse && !other.reverse;
        }
    }
    private record Signature(long bucket,long key) {}

    SamblasterDuplicates(int padding,boolean ignore,boolean accept,boolean remove) {
        this.padding=padding;
        this.ignore=ignore;
        this.accept=accept;
        this.remove=remove;
    }
    long outputCount() { return written; }

    void process(Path input,Path work,List<String> warnings) throws IOException {
        try (var reader=FollowupSupport.textReader(input);
             var writer=Files.newBufferedWriter(work.resolve("alignments.sam"))) {
            var programs=new HashSet<String>();
            String line;
            while ((line=reader.readLine())!=null && line.startsWith("@")) {
                if (line.startsWith("@SQ\t")) reference(line);
                else if (line.startsWith("@PG\t"))
                    for (String f : line.split("\t")) if (f.startsWith("ID:")) programs.add(f.substring(3));
                writer.write(line);
                writer.write('\n');
            }
            if (references.isEmpty() && !accept) throw new IOException("Missing @SQ sequence dictionary");
            bins=totalBases/BIN;
            if (bins>=32768 && !accept) throw new IOException("Reference exceeds the 0.1.25 bin limit");
            String id="OmicsMatic.samblaster";
            for (int n=1;programs.contains(id);n++) id="OmicsMatic.samblaster."+n;
            writer.write("@PG\tID:"+id+"\tPN:OmicsMatic\tVN:"+JLinAlgCli.version()+
                    "\tDS:Native SAMBLASTER 0.1.25 duplicate "+(remove ? "removal" : "marking")+"\n");
            var group=new ArrayList<Row>();
            while (line!=null) {
                records++;
                Row r=parse(line);
                if (group.isEmpty() || !r.name.equals(group.get(0).name)) {
                    if (!group.isEmpty()) emit(group,writer);
                    group.clear();
                    if (!names.add(r.name)) throw bad("Noncontiguous QNAME. Keep every query together");
                }
                group.add(r);
                line=reader.readLine();
            }
            if (!group.isEmpty()) emit(group,writer);
        }
        if (accept) warnings.add("Using existing 0x400 flags only. No new signatures were compared.");
        else {
            if (bins==0) warnings.add("The small reference fits below one bin. Version 0.1.25 loses the first end's strand in this case. Inspect marked records before removal.");
            else if (lastBin) warnings.add("A signature uses the final reference bin. Version 0.1.25 can conflate adjacent bin combinations. Review duplicate flags.");
            if (oversize!=0) warnings.add(oversize+" mapped primary records exceed --max-read-length. Verify the intended padding before interpreting duplicates.");
        }
        if (ignored!=0) warnings.add("Passed through "+ignored+" incomplete groups without searching for duplicates. Review their grouping.");
        if (previouslyFlagged!=0) warnings.add(previouslyFlagged+" records already carried 0x400. Removal tests that bit on each record.");
        warnings.add("Input order matters. Keep a single analysis unit per file. Read groups and library tags do not distinguish duplicates.");
        Files.writeString(work.resolve("summary.tsv"),
                "groups\tinput_records\tpaired_groups\torphan_groups\tboth_unmapped_groups\tignored_groups"+
                "\tduplicate_groups\tpremarked_records\tnewly_flagged_records\tremoved_records\toutput_records\n"+
                names.size()+"\t"+records+"\t"+paired+"\t"+orphan+"\t"+unmapped+"\t"+ignored+"\t"+
                duplicateGroups+"\t"+previouslyFlagged+"\t"+marked+"\t"+(records-written)+"\t"+written+"\n");
    }

    private void reference(String line) throws IOException {
        String name=null;
        int length=0;
        for (String f : line.split("\t")) {
            if (f.startsWith("SN:")) {
                if (name!=null) throw new IOException("Repeated SN on @SQ");
                name=f.substring(3);
            }
            if (f.startsWith("LN:")) {
                if (length!=0) throw new IOException("Repeated LN on @SQ");
                length=integer(f.substring(3),"LN",Integer.MAX_VALUE);
                if (length==0) throw new IOException("Expected positive @SQ LN");
            }
        }
        if (name==null || name.isBlank() || name.equals("*") || length==0 ||
                references.putIfAbsent(name,new Reference(references.size(),length,totalBases))!=null)
            throw new IOException("Supply unique @SQ SN and positive LN fields");
        if (length+2L*padding>Integer.MAX_VALUE) throw new IOException("Reference and padding exceed the supported coordinate range");
        totalBases=Math.addExact(totalBases,length+2L*padding+1);
    }

    private IOException bad(String why) {
        return new IOException("Alignment record "+records+". "+why);
    }
    private int integer(String s,String field,int max) throws IOException {
        if (s.isEmpty() || s.length()>1 && s.charAt(0)=='0') throw bad("Expected a canonical decimal "+field);
        long value=0;
        for (int k=0;k<s.length();k++) {
            char c=s.charAt(k);
            if (c<'0' || c>'9' || (value=value*10+c-'0')>max) throw bad("Invalid "+field);
        }
        return (int)value;
    }

    private Row parse(String text) throws IOException {
        String[] f=text.split("\t",12);
        if (f.length<11 || f[0].isBlank() || f[0].equals("*") || f[0].startsWith("@"))
            throw bad("Expected a named SAM record with at least eleven tab-separated fields");
        int flag=integer(f[1],"FLAG",65535);
        int pos=integer(f[3],"POS",Integer.MAX_VALUE);
        integer(f[4],"MAPQ",255);
        if ((flag&4)!=0 || accept) return new Row(text,f[0],flag,null,0,0,0);
        Reference ref=references.get(f[2]);
        if (ref==null || pos==0) throw bad("Unknown mapped reference or zero POS");
        int span=0, query=0, left=0, right=0;
        boolean aligned=false;
        String cigar=f[5];
        for (int start=0;start<cigar.length();) {
            int k=start;
            while (k<cigar.length() && cigar.charAt(k)>='0' && cigar.charAt(k)<='9') k++;
            if (k==start || k==cigar.length()) throw bad("Invalid CIGAR");
            int n=integer(cigar.substring(start,k),"CIGAR length",Integer.MAX_VALUE);
            if (n==0) throw bad("Zero CIGAR length");
            switch (cigar.charAt(k)) {
                case 'M','X','=' -> {
                    aligned=true;
                    span=Math.addExact(span,n);
                    query=Math.addExact(query,n);
                }
                case 'D','N' -> span=Math.addExact(span,n);
                case 'I' -> query=Math.addExact(query,n);
                case 'S','H' -> {
                    if (aligned) right=Math.addExact(right,n);
                    else left=Math.addExact(left,n);
                }
                case 'P' -> { /* Padding consumes neither coordinate. */ }
                default -> throw bad("Unknown CIGAR operation");
            }
            start=k+1;
        }
        if (!aligned || (long)pos+span-1>ref.length) throw bad("Mapped CIGAR needs an aligned base and valid reference span");
        return new Row(text,f[0],flag,ref,pos-left,Math.addExact(pos+span-1,right),
                Math.addExact(query,Math.addExact(left,right)));
    }

    private End endpoint(Row r,boolean single) throws IOException {
        // In 0.1.25 a mapped orphan or singleton always uses the left coordinate.
        boolean reverse=!single && r.has(16);
        int pos=reverse ? r.end : r.start;
        if (r.length>padding) oversize++;
        if (pos<1-padding || pos>r.ref.length+padding)
            throw bad("Unclipped coordinate exceeds reference padding. Increase --max-read-length");
        long offset=r.ref.offset+padding+pos;
        if (offset/BIN==bins) lastBin=true;
        return new End(pos,r.ref.order,reverse,offset);
    }

    private Signature signature(Row a,Row b) throws IOException {
        if (a==null || b==null || !a.mapped() || !b.mapped()) {
            orphan++;
            End e=endpoint(a!=null && a.mapped() ? a : b,true);
            return new Signature(e.strandBin(),e.offset%BIN);
        }
        paired++;
        End x=endpoint(a,false),y=endpoint(b,false);
        if (x.after(y)) {
            End swap=x;
            x=y;
            y=swap;
        }
        // The published version uses floor(total padded length / 2^27), even for
        // a small dictionary. Replacing it with a ceiling changes duplicate calls.
        long bucket=x.strandBin()*2*bins+y.strandBin();
        return new Signature(bucket,((x.offset%BIN)<<32) | (y.offset%BIN));
    }

    private boolean duplicate(List<Row> group) throws IOException {
        Row first=null,second=null;
        for (Row r : group) {
            if (r.has(NON_PRIMARY)) continue;
            if (r.has(1) && r.has(64)==r.has(128))
                throw bad("Paired primary needs exactly one mate slot");
            if (r.has(1) && r.has(64)) {
                if (first!=null) throw bad("Repeated first primary");
                first=r;
            } else {
                if (second!=null) throw bad("Repeated second primary or mixed pairing");
                second=r;
            }
        }
        if (first==null || second==null) {
            Row one=first==null ? second : first;
            if (one==null || !one.mapped() || one.has(1) && !one.has(8)) {
                if (!ignore) throw bad("No usable primary or missing mate. Check query grouping");
                ignored++;
                return false;
            }
        } else {
            if (!second.has(1)) throw bad("Mixed paired and unpaired primary records");
            if (!first.mapped() && !second.mapped()) {
                unmapped++;
                return false;
            }
        }
        return !seen.add(signature(first,second));
    }

    private void emit(List<Row> group,BufferedWriter out) throws IOException {
        boolean repeated=!accept && duplicate(group);
        if (repeated) duplicateGroups++;
        for (Row row : group) {
            if (row.has(DUP)) previouslyFlagged++;
            else if (repeated) marked++;
            if (remove && (repeated || row.has(DUP))) continue;
            out.write(repeated ? row.marked() : row.text);
            out.write('\n');
            written++;
        }
    }
}
