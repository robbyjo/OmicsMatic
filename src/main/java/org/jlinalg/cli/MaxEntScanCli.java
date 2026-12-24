/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.apache.commons.csv.CSVRecord;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.*;

/** Annotate human SNVs at supplied intron boundaries. Coordinates are 1-based and inclusive. */
final class MaxEntScanCli {
    private MaxEntScanCli() {}

    static final String HELP="""
            study-stats maxentscan --input TSV --fasta hg38.fa[.gz] --models DIR [--format columns|p193] --out NEW
              Supply chrom intron_start intron_end strand pos ref alt, with forward genomic alleles.
              For Table S1 use --format p193 with Intron and Variant (build b38). Preserve tissue order.
              Supply your own 2004 MaxEntScan files. Review excluded.tsv and WARNINGS.md before scores.tsv.
              Scores are research annotations. See docs/literature/maxentscan.md for limits and prerequisites.
            """;

    record Span(String chrom,int lo,int hi) {}
    record Variant(String chrom,int start,int end,String strand,int pos,String ref,String alt) {
        boolean snv() { return ref.length()==1 && alt.length()==1; }
        boolean reverse() { return strand.startsWith("-"); }
        Span base() { return new Span(chrom,pos,pos); }

        Span window(boolean donor) {
            int boundary=donor!=reverse()?start:end;
            int before=donor?3:19,after=donor?5:3;
            long lo=(long)boundary-(reverse()?after:before);
            long hi=(long)boundary+(reverse()?before:after);
            if (pos<lo || pos>hi) return null;
            if (lo<1 || hi>Integer.MAX_VALUE) throw new IllegalArgumentException("Splice window outside reference at "+chrom+":"+pos);
            return new Span(chrom,(int)lo,(int)hi);
        }

        String orient(String forward) {
            if (!reverse()) return forward;
            var s=new StringBuilder(forward.length());
            for (int i=forward.length()-1;i>=0;i--) s.append("TGCA".charAt("ACGT".indexOf(forward.charAt(i))));
            return s.toString();
        }
    }

    static Variant parse(CSVRecord row,boolean p193) throws IOException {
        String chrom,start,end,strand,pos,ref,alt;
        if (p193) {
            var i=field(row,"Intron").split("_",-1);
            var v=field(row,"Variant").split("_",-1);
            if (i.length!=4 || v.length!=5 || !v[4].equals("b38") || !i[0].equals(v[0]))
                throw new IOException("Expected matched Table S1 intron and b38 variant at record "+row.getRecordNumber());
            chrom=i[0]; start=i[1]; end=i[2]; strand=i[3]; pos=v[1]; ref=v[2]; alt=v[3];
        } else {
            chrom=field(row,"chrom"); start=field(row,"intron_start"); end=field(row,"intron_end");
            strand=field(row,"strand"); pos=field(row,"pos"); ref=field(row,"ref"); alt=field(row,"alt");
        }
        boolean validStrand=strand.equals("-") || strand.equals("+")
                || (p193 && (strand.matches("-(,-)+") || strand.matches("\\+(,\\+)+")));
        if (!chrom.matches("[A-Za-z0-9_.-]+") || !validStrand || !ref.matches("[ACGT]+") ||
                !alt.matches("[ACGT]+") || ref.equals(alt)) throw new IOException(
                "Check chromosome, strand and distinct uppercase DNA alleles at record "+row.getRecordNumber());
        var r=new Variant(chrom,positive(start,"intron_start"),positive(end,"intron_end"),strand,positive(pos,"pos"),ref,alt);
        if (r.start>r.end) throw new IOException("Reversed intron coordinates at record "+row.getRecordNumber());
        return r;
    }

    // Read only the requested substrings into memory. No uncompressed assembly or index is created.
    static Map<Span,String> extract(Path fasta,Collection<Span> spans) throws IOException {
        var requests=new HashMap<String,List<Span>>();
        var result=new HashMap<Span,String>();
        for (Span span:spans) requests.computeIfAbsent(span.chrom,k->new ArrayList<>()).add(span);
        for (var list:requests.values()) list.sort(Comparator.comparingInt(Span::lo));
        var names=new HashSet<String>();
        try (var reader=FollowupSupport.textReader(fasta)) {
            List<Span> list=List.of();
            long offset=0;
            int next=0;
            String previous="";
            for (String line;(line=reader.readLine())!=null;) {
                if (line.startsWith(">")) {
                    String name=line.substring(1).split("\\s+",2)[0];
                    if (name.isBlank() || !names.add(name)) throw new IOException("Blank or duplicate FASTA contig "+name);
                    list=requests.getOrDefault(name,List.of());
                    next=0;
                    offset=0;
                    previous="";
                } else if (!line.isEmpty()) {
                    if (names.isEmpty()) throw new IOException("Expected FASTA header");
                    if (next==list.size()) continue;
                    if (line.indexOf(' ')>=0 || line.indexOf('\t')>=0) throw new IOException("Unexpected FASTA whitespace");
                    long last=offset+line.length();
                    while (next<list.size() && list.get(next).lo<=last) {
                        Span region=list.get(next);
                        if (region.hi>last) break;
                        int left=(int)(region.lo-1-offset), right=(int)(region.hi-offset);
                        String seq;
                        if (left>=0) seq=line.substring(left,right);
                        else {
                            int from=previous.length()+left;
                            seq=right<=0?previous.substring(from,previous.length()+right)
                                        :previous.substring(from)+line.substring(0,right);
                        }
                        seq=seq.toUpperCase(Locale.ROOT);
                        if (!seq.matches("[ACGT]+")) throw new IOException("Ambiguous FASTA bases at "+region.chrom+":"+region.lo);
                        result.put(region,seq);
                        next++;
                    }
                    if (next<list.size()) {
                        // A longer span can delay a shorter nested request until the same or next line.
                        int keep=(int)Math.max(0,last-list.get(next).lo+1);
                        if (keep<=line.length()) previous=line.substring(line.length()-keep);
                        else previous=previous.substring(previous.length()+line.length()-keep)+line;
                    }
                    offset=last;
                }
            }
        }
        for (Span span:spans) if (!result.containsKey(span))
            throw new IOException("Missing FASTA interval "+span.chrom+":"+span.lo+"-"+span.hi+". Check exact contig names and assembly");
        return result;
    }

    static void run(Pin input,Path dir,Map<String,String> opts,Map<String,Object> manifest,List<String> warnings) throws IOException {
        String format=opts.getOrDefault("format","columns");
        if (!Set.of("columns","p193").contains(format)) throw new IOException("Use --format columns or p193");
        boolean p193=format.equals("p193");
        if (!opts.containsKey("models") || opts.get("models").isBlank())
            throw new Unavailable("Supply --models with your own MaxEntScan 2004 installation. See docs/literature/maxentscan.md");
        var model=MaxEntScanModel.load(Path.of(opts.get("models")),manifest);
        if (!opts.containsKey("fasta")) throw new Unavailable("Supply a matching unindexed or indexed human --fasta (hg38 for P193)");
        var fasta=input(opts,"fasta");
        var variants=new ArrayList<Variant>();
        String[] keys=p193 ? new String[]{"Intron","Variant"} :
                new String[]{"chrom","intron_start","intron_end","strand","pos","ref","alt"};
        try (var table=open(input.path(),keys)) {
            for (var row:table) variants.add(parse(row,p193));
        }
        if (variants.isEmpty()) throw new IOException("No intron and variant records");
        manifest.put("fasta_sha256",fasta.sha256());
        manifest.put("format",format);
        manifest.put("rows",variants.size());
        var spans=new LinkedHashSet<Span>();
        int repeated=0;
        for (Variant v:variants) {
            if (v.strand.length()>1) repeated++;
            if (!v.snv()) continue;
            spans.add(v.base());
            for (boolean donor:new boolean[]{true,false}) {
                var span=v.window(donor);
                if (span!=null) spans.add(span);
            }
        }
        if (repeated>0) warnings.add(repeated+" repeated same-strand lists in Table S1. Used their shared orientation and retained every record.");
        var sequences=extract(fasta.path(),spans);
        fasta.check();
        report(dir,variants,sequences,model,manifest,warnings);
    }

    static void report(Path dir,List<Variant> variants,Map<Span,String> seq,MaxEntScanModel model,
                       Map<String,Object> manifest,List<String> warnings) throws IOException {
        int record=0,indels=0,outside=0,donors=0,acceptors=0;
        try (var scores=output(dir,"scores.tsv","record","chrom","intron_start","intron_end","strand","pos","ref","alt",
                    "site","window_start","window_end","ref_score","alt_score","diff",
                    "MaxEntScan_ref","MaxEntScan_alt","MaxEntScan_diff");
             var skipped=output(dir,"excluded.tsv","record","reason")) {
            for (Variant v:variants) {
                record++;
                if (!v.snv()) {
                    skipped.printRecord(record,"non_snv");
                    indels++;
                    continue;
                }
                if (!v.ref.equals(seq.get(v.base()))) throw new IOException(
                        "REF disagreement at record "+record+". Verify the human reference assembly and forward genomic alleles");
                boolean found=false;
                for (boolean donor:new boolean[]{true,false}) {
                    Span w=v.window(donor);
                    if (w==null) continue;
                    found=true;
                    String ref=seq.get(w);
                    int at=v.pos-w.lo;
                    String alt=ref.substring(0,at)+v.alt+ref.substring(at+1);
                    double a=model.score(v.orient(ref),donor);
                    double b=model.score(v.orient(alt),donor);
                    scores.printRecord(record,v.chrom,v.start,v.end,v.strand,v.pos,v.ref,v.alt,donor?"donor":"acceptor",
                            w.lo,w.hi,a,b,a-b,three(a),three(b),three(a-b));
                    if (donor) donors++;
                    else acceptors++;
                }
                if (!found) {
                    skipped.printRecord(record,"outside_window");
                    outside++;
                }
            }
        }
        manifest.put("donors",donors);
        manifest.put("acceptors",acceptors);
        manifest.put("outside_window",outside);
        manifest.put("non_snv",indels);
        if (indels+outside>0) warnings.add("See excluded.tsv for "+indels+" non-SNV rows and "+outside+
                " SNVs outside the annotated splice windows. These have no scores. Check input and contig coordinates.");
        if (donors+acceptors==0) warnings.add("No eligible sites. Review the intron and variant pairs before interpretation.");
        warnings.add("Record numbers follow input order. Positive diff means REF scores higher than ALT. "+
                "Review both sites for overlapping windows. No cryptic-site search or clinical classification was performed.");
    }

    private static String three(double x) { return String.format(Locale.ROOT,"%.3f",x); }
}
