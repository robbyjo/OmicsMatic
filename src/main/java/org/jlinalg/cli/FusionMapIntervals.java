/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.regex.Pattern;

/** Position-only comparisons of existing calls against paired human gene intervals. */
final class FusionMapIntervals {
    private FusionMapIntervals() {}
    private static final Pattern LOCUS=Pattern.compile("([^:\\s]+):([0-9]+)-([0-9]+)");
    private record Region(String contig,long start,long end) {
        boolean contains(long point) { return start<=point && point<=end; }
    }
    private record Call(FusionMapReport.Row row,String first,String second) {
        boolean matches(Region a,Region b) {
            return first.equals(a.contig) && a.contains(row.posA())
                    && second.equals(b.contig) && b.contains(row.posB());
        }
    }

    private static Region parse(String text) {
        var match=LOCUS.matcher(text);
        if (!match.matches()) return null;
        try {
            long start=Long.parseLong(match.group(2)), end=Long.parseLong(match.group(3));
            return start>0 && start<=end ? new Region(match.group(1),start,end) : null;
        } catch (NumberFormatException ex) {
            return null;
        }
    }

    private static boolean missing(String s) { return s.isEmpty() || s.equals("NA"); }

    private static String contig(String s,boolean addChr) throws IOException {
        if (addChr && s.regionMatches(true,0,"chr",0,3))
            throw new IOException("Report contig already prefixed. Omit --add-chr");
        return addChr?"chr"+s:s;
    }

    private static Map<String,Integer> header(String line) throws IOException {
        if (line==null) throw new IOException("Missing interval table header");
        var fields=line.split("\t",-1);
        var idx=new HashMap<String,Integer>();
        for (int i=0;i<fields.length;i++)
            if (fields[i].isBlank() || idx.put(fields[i],i)!=null)
                throw new IOException("Supply distinct column names in the interval table");
        for (String required:List.of("cell.line","location donor gene","location acceptor gene","truepositive","FusionMap"))
            if (!idx.containsKey(required)) throw new IOException("Missing column "+required+" in the interval table");
        return idx;
    }

    static Map<String,Long> compare(FusionMapReport report,Path intervals,Path folder,
                                    boolean addChr,List<String> warnings) throws IOException {
        var calls=new ArrayList<Call>();
        var contigs=new HashSet<String>();
        for (var row:report.rows()) {
            var call=new Call(row,contig(row.chrA(),addChr),contig(row.chrB(),addChr));
            calls.add(call);
            contigs.add(call.first);
            contigs.add(call.second);
        }
        var m=new TreeMap<String,Long>();
        m.put("input_rows",(long)calls.size());
        for (String key:List.of("interval_rows","match","absent","missing","malformed","agree","different",
                "unchecked","hits","output_rows","unseen_contigs")) m.put(key,0L);
        boolean common=false;
        try (var source=FollowupSupport.textReader(intervals);
             var comparison=Files.newBufferedWriter(folder.resolve("comparisons.tsv"));
             var details=Files.newBufferedWriter(folder.resolve("hits.tsv"))) {
            var idx=header(source.readLine());
            comparison.write("row\tcell_line\tpair\tstatus\thits\texpected\tconcordance\n");
            details.write("interval_row\treport_row\tid\torientation\tchromosome1\tposition1\tchromosome2\tposition2\n");
            String line;
            while ((line=source.readLine())!=null) {
                long n=m.merge("interval_rows",1L,Long::sum);
                var f=line.split("\t",-1);
                if (f.length!=idx.size() || line.indexOf('\ufffd')>=0 ||
                        line.chars().anyMatch(c->c!='\t' && Character.isISOControl(c)))
                    throw new IOException("Check encoding and interval column count at data row "+n);
                String sample=f[idx.get("cell.line")], pair=f[idx.get("truepositive")], expected=f[idx.get("FusionMap")];
                String left=f[idx.get("location donor gene")], right=f[idx.get("location acceptor gene")];
                if (sample.isBlank() || pair.isBlank()) throw new IOException("Missing sample or pair at interval row "+n);
                Region a=parse(left), b=parse(right);
                String status,agreement="UNCHECKED";
                int hits=0;
                if (missing(left) || missing(right)) status="MISSING";
                else if (a==null || b==null) status="MALFORMED";
                else {
                    boolean first=contigs.contains(a.contig), second=contigs.contains(b.contig);
                    common|=first || second;
                    if (!first || !second) m.merge("unseen_contigs",1L,Long::sum);
                    for (var call:calls) {
                        boolean forward=call.matches(a,b), reverse=call.matches(b,a);
                        if (!forward && !reverse) continue;
                        hits++;
                        var r=call.row;
                        String direction=forward?(reverse?"BOTH":"FORWARD"):"REVERSE";
                        details.write(n+"\t"+r.number()+"\t"+r.id()+"\t"+direction+"\t"
                                +call.first+"\t"+r.posA()+"\t"+call.second+"\t"+r.posB()+"\n");
                    }
                    status=hits>0?"MATCH":"ABSENT";
                    if (!calls.isEmpty() && (expected.equals("NA") || expected.equals(pair)))
                        agreement=(expected.equals("NA") == (hits==0))?"AGREE":"DIFFERENT";
                    m.merge("output_rows",1L,Long::sum);
                    m.merge("hits",(long)hits,Long::sum);
                }
                m.merge(status.toLowerCase(Locale.ROOT),1L,Long::sum);
                m.merge(agreement.toLowerCase(Locale.ROOT),1L,Long::sum);
                comparison.write(n+"\t"+sample+"\t"+pair+"\t"+status+"\t"+hits+"\t"+expected+"\t"+agreement+"\n");
            }
        }
        if (!common && !calls.isEmpty() && m.get("output_rows")>0)
            throw new IOException("No shared chromosomes. Check assembly, names and --add-chr");
        if (calls.isEmpty()) {
            warnings.add("WARNING. No report rows. Do not interpret absence or concordance.");
            m.put("output_rows",0L);
        }
        if (m.get("unseen_contigs")>0)
            warnings.add("WARNING. Some interval contigs are absent from the call list. Check for mixed naming and assembly.");
        if (m.get("missing")+m.get("malformed")>0)
            warnings.add(0,"WARNING. Missing or malformed intervals were skipped. Check MISSING and MALFORMED in comparisons.tsv.");
        if (m.get("different")>0 || m.get("unchecked")>0)
            warnings.add("WARNING. Inspect DIFFERENT and UNCHECKED rows before interpreting concordance.");
        warnings.add("WARNING. Unordered coordinate overlap only. Verify reference assemblies. "
                +"The interval table supplies the cell line and labels. Pooled calls cannot establish sample identity.");
        return m;
    }
}
