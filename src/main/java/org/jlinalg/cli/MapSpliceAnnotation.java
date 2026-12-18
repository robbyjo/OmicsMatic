/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.MapSpliceGenes.*;

/** Independent, strand-specific annotation of existing human fusion junctions. */
final class MapSpliceAnnotation {
    private MapSpliceAnnotation() {}
    private record Event(String[] row, Point left, Point right, Set<String> first, Set<String> second) {}

    private static void require(boolean valid,String detail,int row) throws IOException {
        if (!valid) throw new IOException("Data row "+row+". "+detail);
    }

    private static long integer(String text,int n) throws IOException {
        try {
            if (text.isEmpty() || !text.chars().allMatch(c->c>='0' && c<='9')) throw new NumberFormatException();
            return Long.parseLong(text);
        } catch (NumberFormatException ex) {
            throw new IOException("Expected a nonnegative integer at data row "+n);
        }
    }

    private static Point point(String chromosome,String coordinate,char sign,boolean addChr,int n)
            throws IOException {
        require(!chromosome.isBlank() && chromosome.chars().noneMatch(Character::isWhitespace),
                "Use chromosome names without whitespace",n);
        require(!addChr || !chromosome.regionMatches(true,0,"chr",0,3),
                "Remove --add-chr for prefixed chromosomes",n);
        long position=integer(coordinate,n);
        require(position>0,"Use positive one-based coordinates",n);
        return new Point(addChr?"chr"+chromosome:chromosome,position,String.valueOf(sign));
    }

    private static Set<String> symbols(String cell,int n) throws IOException {
        var names=new TreeSet<String>();
        String text=cell.endsWith(",") ? cell.substring(0,cell.length()-1) : cell;
        for (String name:text.split(",",-1)) {
            require(!name.isBlank() && name.equals(name.strip()) && names.add(name),
                    "Invalid or repeated supplied symbol",n);
        }
        return names;
    }

    private static List<Event> readEvents(Path file,boolean audit,boolean addChr,Set<Point> points) throws IOException {
        var events=new ArrayList<Event>();
        try (var reader=FollowupSupport.textReader(file)) {
            String line;
            while ((line=reader.readLine())!=null) {
                int n=events.size()+1;
                require(line.indexOf('\ufffd')<0 && line.chars().noneMatch(c->c!='\t' && Character.isISOControl(c)),
                        "Check encoding and control characters",n);
                String[] f=line.split("\t",-1);
                int width=audit?62:57;
                require(f.length==width || f.length==width+1 && f[width].isEmpty(),
                        "Expected "+width+" headerless tab-separated fields with at most one trailing tab",n);
                String[] chr=f[0].split("~",-1);
                require(chr.length==2 && f[5].matches("[+-]{2}"),"Check chromosome pair and two strands",n);
                require(!f[3].isBlank(),"Missing junction ID",n);
                require(integer(f[4],n)<=Integer.MAX_VALUE,"Support exceeds the comparison reader limit",n);
                Point a=point(chr[0],f[1],f[5].charAt(0),addChr,n);
                Point b=point(chr[1],f[2],f[5].charAt(1),addChr,n);
                if (audit) {
                    require(f[57].equals("from_fusion") && f[58].equals("fusion"),
                            "Audit only the well-annotated fusion partition",n);
                    require(f[59].equals(a.strand()+","+b.strand()),"Annotation and event strands disagree",n);
                }
                events.add(new Event(f,a,b,audit?symbols(f[60],n):Set.of(),audit?symbols(f[61],n):Set.of()));
                points.add(a);
                points.add(b);
            }
        }
        return events;
    }

    private record Assignment(List<Hit> hits,String status) {}

    private static Assignment assign(int n,String side,Point p,Set<String> supplied,Index index,
                                     Set<String> types,boolean preferExon,Writer endpoints,
                                     Writer candidates,Map<String,Long> metrics) throws IOException {
        List<Hit> all=index.hits().getOrDefault(p,List.of());
        List<Hit> eligible=new ArrayList<>();
        for (Hit hit:all) {
            if (hit.symbol().contains(",") || Set.of("NA",".","-","N/A").contains(hit.symbol()))
                throw new IOException("Unrepresentable gene symbol at row "+n+". Check gene_name in the GTF");
            if (!types.isEmpty() && hit.geneType().isEmpty())
                throw new IOException("Unspecified gene type at row "+n+". Supply a typed GTF or omit --gene-types");
            if (types.isEmpty() || types.contains(hit.geneType())) eligible.add(hit);
        }
        boolean exonTie=preferExon && eligible.size()>1 && eligible.stream().anyMatch(Hit::exon);
        if (exonTie) eligible.removeIf(h->!h.exon());
        if (!index.contigs().contains(p.chromosome())) metrics.merge("absent_contig_ends",1L,Long::sum);
        if (all.size()>1) metrics.merge("multiple_span_ends",1L,Long::sum);
        if (eligible.size()>1) metrics.merge("ambiguous_ends",1L,Long::sum);
        if (eligible.isEmpty()) metrics.merge("missing_ends",1L,Long::sum);
        var names=new TreeSet<String>();
        for (Hit h:eligible) names.add(h.symbol());
        for (Hit h:all) {
            boolean allowed=types.isEmpty() || types.contains(h.geneType());
            boolean selected=allowed && (!exonTie || h.exon());
            candidates.write(String.join("\t",Integer.toString(n),side,h.geneId(),h.symbol(),h.geneType(),
                    Boolean.toString(h.exon()),Boolean.toString(h.start()),Boolean.toString(h.end()),
                    Boolean.toString(allowed),Boolean.toString(selected))+"\n");
        }
        String status=supplied.isEmpty()?"UNCHECKED"
                :eligible.size()==1 && names.equals(supplied)?"EXACT"
                :names.containsAll(supplied)?"INCLUDED"
                :Collections.disjoint(supplied,names)?"DIFFERENT":"PARTIAL";
        metrics.merge(status.toLowerCase(Locale.ROOT)+"_ends",1L,Long::sum);
        endpoints.write(String.join("\t",Integer.toString(n),side,p.chromosome(),Long.toString(p.position()),
                p.strand(),String.join(",",supplied),Integer.toString(eligible.size()),String.join(",",names),status)+"\n");
        return new Assignment(eligible,status);
    }

    static Map<String,Long> annotate(Path input,Path gtf,Path folder,boolean audit,boolean addChr,
                                     Set<String> types,boolean preferExon,List<String> warnings) throws IOException {
        var points=new HashSet<Point>();
        var events=readEvents(input,audit,addChr,points);
        Index index=MapSpliceGenes.read(gtf,points);
        if (!points.isEmpty() && points.stream().noneMatch(p->index.contigs().contains(p.chromosome())))
            throw new IOException("No shared chromosomes. Check genome assembly, names and --add-chr");
        if (preferExon && index.exonRows()==0)
            warnings.add("WARNING. The GTF contains no exon rows. Supply exon features to apply --prefer-exon.");
        Map<String,Long> m=new TreeMap<>();
        m.put("input_rows",(long)events.size());
        m.put("unique_stranded_points",(long)points.size());
        m.put("gtf_genes",index.geneRows());
        m.put("gtf_exons",index.exonRows());
        for (String key:List.of("absent_contig_ends","multiple_span_ends","missing_ends","ambiguous_ends",
                "missing","ambiguous","same_gene","keep","exact_ends","different_ends","partial_ends",
                "included_ends","unchecked_ends","both_exact")) m.put(key,0L);
        try (var endpoints=Files.newBufferedWriter(folder.resolve("endpoints.tsv"));
             var candidates=Files.newBufferedWriter(folder.resolve("candidates.tsv"));
             var decisions=Files.newBufferedWriter(folder.resolve("decisions.tsv"));
             var report=Files.newBufferedWriter(folder.resolve("fusions_well_annotated.txt"))) {
            endpoints.write("row\tside\tchromosome\tposition\tstrand\tsupplied\tcandidates\tsymbols\tstatus\n");
            candidates.write("row\tside\tgene_id\tsymbol\tgene_type\texon\tstart\tend\teligible\tselected\n");
            decisions.write("row\tid\tdecision\tleft_candidates\tright_candidates\toutput_row\n");
            int n=0;
            for (Event event:events) {
                n++;
                var a=assign(n,"A",event.left,event.first,index,types,preferExon,endpoints,candidates,m);
                var b=assign(n,"B",event.right,event.second,index,types,preferExon,endpoints,candidates,m);
                int left=a.hits.size(),right=b.hits.size();
                if (a.status.equals("EXACT") && b.status.equals("EXACT")) m.merge("both_exact",1L,Long::sum);
                String decision;
                if (left==0 || right==0) decision="MISSING";
                else if (left>1 || right>1) decision="AMBIGUOUS";
                else {
                    Hit x=a.hits.get(0),y=b.hits.get(0);
                    if (x.geneId().equals(y.geneId()) || x.symbol().equals(y.symbol())) decision="SAME_GENE";
                    else {
                        decision="KEEP";
                        for (int i=0;i<57;i++) {
                            report.write(event.row[i]);
                            report.write('\t');
                        }
                        report.write("from_fusion\tfusion\t"+event.left.strand()+","+event.right.strand()
                                +"\t"+x.symbol()+",\t"+y.symbol()+",\t\n");
                    }
                }
                long count=m.merge(decision.toLowerCase(Locale.ROOT),1L,Long::sum);
                decisions.write(n+"\t"+event.row[3]+"\t"+decision+"\t"+left+"\t"+right+"\t"
                        +(decision.equals("KEEP")?Long.toString(count):"")+"\n");
            }
        }
        m.put("output_rows",m.get("keep"));
        if (m.get("absent_contig_ends")>0)
            warnings.add("WARNING. Some contigs are absent from the GTF. Check assembly and chromosome names.");
        if (m.get("multiple_span_ends")>0)
            warnings.add("WARNING. Multiple genes overlap some positions. Check all alternatives and filters in candidates.tsv.");
        if (m.get("keep")!=events.size())
            warnings.add("WARNING. Some rows are missing, ambiguous or within one gene. Review decisions.tsv before comparing callers.");
        if (m.get("different_ends")+m.get("partial_ends")>0)
            warnings.add(0,"WARNING. Supplied symbols disagree with the GTF selection. Check endpoints.tsv and the annotation release. "
                    +"Output uses the independently assigned symbols. No aliases are substituted.");
        return m;
    }
}
