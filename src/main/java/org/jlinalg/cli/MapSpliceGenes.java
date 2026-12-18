/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;

/** Same-strand human GTF overlaps at a fixed set of one-based junction ends. */
final class MapSpliceGenes {
    private MapSpliceGenes() {}

    record Point(String chromosome,long position,String strand) {}
    /** Exon start and end refer to genomic coordinates on either strand. */
    record Hit(String geneId,String symbol,boolean exon,boolean start,boolean end,String geneType) {}
    record Index(Map<Point,List<Hit>> hits,long geneRows,long exonRows,Set<String> contigs) {}

    private static final Comparator<Hit> ORDER=Comparator.comparing(Hit::symbol).thenComparing(Hit::geneId);

    // Store a single definition per versioned gene ID, never a list of all exons.
    private static final class Gene {
        final String id,symbol,chromosome,strand;
        long start,end;
        String type="";

        Gene(Attributes a,String chromosome,String strand) {
            id=a.id;
            symbol=a.name;
            this.chromosome=chromosome;
            this.strand=strand;
        }

        void define(long left,long right,String geneType,long line) throws IOException {
            if (start!=0 && (start!=left || end!=right || !type.equals(geneType)))
                throw invalid(line,"conflicting gene features for one gene_id");
            start=left;
            end=right;
            type=geneType;
        }
    }

    private static final class Overlap {
        boolean gene,exon,start,end;
    }

    private static final class Site {
        final Point point;
        final Map<Gene,Overlap> overlaps=new HashMap<>();
        Site(Point point) { this.point=point; }

        void add(Gene gene,boolean isGene,long left,long right) {
            if (!point.strand.equals(gene.strand)) return;
            var overlap=overlaps.computeIfAbsent(gene,k->new Overlap());
            if (isGene) {
                overlap.gene=true;
            } else {
                overlap.exon=true;
                overlap.start|=point.position==left;
                overlap.end|=point.position==right;
            }
        }

        List<Hit> finish() throws IOException {
            var result=new ArrayList<Hit>(overlaps.size());
            for (var entry:overlaps.entrySet()) {
                Gene gene=entry.getKey();
                Overlap o=entry.getValue();
                if (!o.gene)
                    throw new IOException("GTF exon overlaps a query without a matching gene span. "
                            +"Supply gene and exon features from the same annotation release.");
                result.add(new Hit(gene.id,gene.symbol,o.exon,o.start,o.end,gene.type));
            }
            result.sort(ORDER);
            return List.copyOf(result);
        }
    }

    static Index read(Path gtf,Collection<Point> queries) throws IOException {
        Map<Point,Site> sites=new LinkedHashMap<>();
        Map<String,List<Site>> byContig=new HashMap<>();
        for (Point point:queries) {
            if (point==null || !valid(point.chromosome) || point.position<1 ||
                    !("+".equals(point.strand) || "-".equals(point.strand)))
                throw new IOException("Expected a contig, positive one-based position and + or - strand");
            if (sites.containsKey(point)) continue;
            Site site=new Site(point);
            sites.put(point,site);
            byContig.computeIfAbsent(point.chromosome,k->new ArrayList<>()).add(site);
        }
        for (var list:byContig.values()) list.sort(Comparator.comparingLong(s->s.point.position));

        var contigs=new TreeSet<String>();
        var genes=new HashMap<String,Gene>();
        long geneRows=0,exonRows=0,line=0;
        int[] tabs=new int[8];
        try (var reader=FollowupSupport.textReader(gtf)) {
            String text;
            while ((text=reader.readLine())!=null) {
                line++;
                if (text.isEmpty() || text.charAt(0)=='#') continue;
                fields(text,tabs,line);
                int feature=tabs[1]+1;
                if (tabs[2]-feature!=4) continue;
                boolean isGene=text.startsWith("gene",feature);
                if (!isGene && !text.startsWith("exon",feature)) continue;
                String chr=text.substring(0,tabs[0]);
                if (!valid(chr) || text.indexOf('\ufffd')>=0 || text.indexOf('\0')>=0)
                    throw invalid(line,"invalid contig or text encoding");
                long left=coordinate(text,tabs[2]+1,tabs[3],line);
                long right=coordinate(text,tabs[3]+1,tabs[4],line);
                if (right<left) throw invalid(line,"end precedes start");
                char direction=text.charAt(tabs[5]+1);
                if (tabs[6]-tabs[5]!=2 || (direction!='+' && direction!='-'))
                    throw invalid(line,"expected + or - strand");
                String strand=direction=='+'?"+":"-";
                Attributes a=attributes(text,tabs[7]+1,isGene,line);
                Gene gene=genes.get(a.id);
                if (gene==null) {
                    gene=new Gene(a,chr,strand);
                    genes.put(a.id,gene);
                } else if (!gene.symbol.equals(a.name) || !gene.chromosome.equals(chr) || !gene.strand.equals(strand)) {
                    throw invalid(line,"inconsistent gene_name, contig or strand for one gene_id");
                }
                if (isGene) {
                    geneRows++;
                    contigs.add(chr);
                    gene.define(left,right,a.type,line);
                } else exonRows++;

                var list=byContig.get(chr);
                if (list==null) continue;
                // Features may arrive in any order. Visit only points in this closed interval.
                for (int i=lowerBound(list,left);i<list.size();i++) {
                    Site site=list.get(i);
                    if (site.point.position>right) break;
                    site.add(gene,isGene,left,right);
                }
            }
        }
        if (geneRows==0) throw new IOException("Missing GTF gene features. Supply a complete human annotation.");
        var hits=new LinkedHashMap<Point,List<Hit>>();
        for (Site site:sites.values()) hits.put(site.point,site.finish());
        return new Index(Collections.unmodifiableMap(hits),geneRows,exonRows,Collections.unmodifiableSet(contigs));
    }

    private static int lowerBound(List<Site> sites,long target) {
        int lo=0,hi=sites.size();
        while (lo<hi) {
            int mid=(lo+hi)>>>1;
            if (sites.get(mid).point.position<target) lo=mid+1;
            else hi=mid;
        }
        return lo;
    }

    private static void fields(String text,int[] tabs,long line) throws IOException {
        int start=0;
        for (int i=0;i<tabs.length;i++) {
            int tab=text.indexOf('\t',start);
            if (tab<=start) throw invalid(line,"expected nine tab-separated GTF fields");
            tabs[i]=tab;
            start=tab+1;
        }
        if (start>=text.length() || text.indexOf('\t',start)>=0)
            throw invalid(line,"expected nine tab-separated GTF fields");
    }

    private static long coordinate(String text,int from,int to,long line) throws IOException {
        long value=0;
        for (int i=from;i<to;i++) {
            int digit=text.charAt(i)-'0';
            if (digit<0 || digit>9 || value>(Long.MAX_VALUE-digit)/10)
                throw invalid(line,"expected positive one-based coordinates");
            value=value*10+digit;
        }
        if (value==0) throw invalid(line,"expected positive one-based coordinates");
        return value;
    }

    private record Attributes(String id,String name,String type) {}

    private static Attributes attributes(String text,int offset,boolean gene,long line) throws IOException {
        String id=null,name=null,type="";
        int n=text.length();
        while (offset<n) {
            while (offset<n && text.charAt(offset)==' ') offset++;
            if (offset==n) break;
            int key=offset;
            while (offset<n && text.charAt(offset)!=' ' && text.charAt(offset)!=';') offset++;
            if (offset==key || offset==n || text.charAt(offset)==';')
                throw invalid(line,"malformed GTF attribute");
            int size=offset-key;
            boolean isId=size==7 && text.startsWith("gene_id",key);
            boolean isName=size==9 && text.startsWith("gene_name",key);
            boolean isType=gene && ((size==9 && text.startsWith("gene_type",key))
                    || (size==12 && text.startsWith("gene_biotype",key)));
            while (offset<n && text.charAt(offset)==' ') offset++;
            if (offset==n || text.charAt(offset)==';') throw invalid(line,"missing GTF attribute value");
            if (text.charAt(offset)=='"') {
                int first=++offset;
                int end=text.indexOf('"',offset);
                while (end>first && text.charAt(end-1)=='\\') end=text.indexOf('"',end+1);
                if (end<0) throw invalid(line,"unterminated quoted attribute");
                if (isId || isName || isType) {
                    String value=text.substring(first,end);
                    if (!valid(value)) throw invalid(line,"empty or invalid gene attribute");
                    if (isId) {
                        if (id!=null) throw invalid(line,"duplicate gene_id");
                        id=value;
                    } else if (isName) {
                        if (name!=null) throw invalid(line,"duplicate gene_name");
                        name=value;
                    } else {
                        if (!type.isEmpty() && !type.equals(value)) throw invalid(line,"conflicting gene types");
                        type=value;
                    }
                }
                offset=end+1;
                while (offset<n && text.charAt(offset)==' ') offset++;
                if (offset<n && text.charAt(offset)!=';') throw invalid(line,"missing attribute separator");
            } else {
                if (isId || isName || isType) throw invalid(line,"expected quoted gene attribute");
                int end=text.indexOf(';',offset);
                offset=end<0?n:end;
            }
            offset++;
        }
        if (id==null || name==null) throw invalid(line,"missing gene_id or gene_name");
        return new Attributes(id,name,type);
    }

    private static boolean valid(String value) {
        return value!=null && !value.isBlank() && !value.equals(".") && value.strip().equals(value)
                && value.indexOf('\ufffd')<0 && value.chars().noneMatch(Character::isISOControl);
    }

    private static IOException invalid(long line,String detail) {
        return new IOException("GTF line "+line+". "+detail);
    }
}
