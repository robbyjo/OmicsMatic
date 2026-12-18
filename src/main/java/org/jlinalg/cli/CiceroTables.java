/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.math.BigDecimal;
import java.math.RoundingMode;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.CiceroRanking.*;

/** Read one human CICERO frame table and write the 55-column final report. */
final class CiceroTables {
    private CiceroTables() {}
    private static final String BASE="sample geneA chrA posA ortA featureA geneB chrB posB ortB featureB sv_ort"
            +" readsA readsB matchA matchB repeatA repeatB coverageA coverageB ratioA ratioB qposA qposB"
            +" total_readsA total_readsB contig type";
    private static final List<String> REQUIRED=List.of((BASE+" sv_inframe sv_posB_adjusted").split(" "));
    static final List<String> FINAL=columns();
    private static List<String> columns() {
        List<String> names=new ArrayList<>(List.of(BASE.split(" ")));
        names.addAll(List.of("score","rating","medal","functional effect","frame"));
        for (String side:List.of("A","B"))
            for (String suffix:List.of("","_codon","_exon","_anchor_type","_coding_base_number",
                    "_last_coding_base_number","_AA_index","_contig_index"))
                names.add("sv_refseq"+side+suffix);
        names.addAll(List.of("sv_AA","sv_desc","sv_processing_exception","sv_general_info","sv_interstitial_AA","sv_frame_index"));
        return List.copyOf(names);
    }

    private static void check(boolean valid,String message) throws IOException {
        if (!valid) throw new IOException(message);
    }
    private static String cell(String value,String field) throws IOException {
        check(!value.isBlank() && value.strip().equals(value) && value.chars().noneMatch(Character::isISOControl)
                && value.indexOf('\ufffd')<0,"Invalid "+field);
        return value;
    }
    private static long integer(String value,String name) throws IOException {
        check(value.matches("[0-9]+"),"Expected a nonnegative integer in "+name);
        long n=Long.parseLong(value);
        check(n<=Integer.MAX_VALUE,"Value too large in "+name);
        return n;
    }
    private static double number(Map<String,String> fields,String name,boolean fraction) throws IOException {
        double value=Double.parseDouble(cell(fields.get(name),name));
        check(Double.isFinite(value) && value>=0 && (!fraction || value<=1),"Out of range "+name);
        return value;
    }
    static Prior references(Path pairs,Path itds,List<String> warnings) throws IOException {
        Set<Pair> known=new HashSet<>();
        Set<String> genes=new HashSet<>();
        int descending=0;
        try (var reader=FollowupSupport.textReader(pairs)) {
            String line;
            while ((line=reader.readLine())!=null) {
                String[] fields=line.split("\t",-1);
                check(fields.length>=2,"Expected two partner symbols in --known-fusions");
                String a=cell(fields[0],"first partner"),b=cell(fields[1],"second partner");
                // In 0.3.0 a descending reference row becomes a self-pair for its
                // second symbol. Only the candidate comparison is fully symmetric.
                if (a.compareTo(b)>0) {
                    descending++;
                    a=b;
                }
                known.add(Pair.of(a,b));
                genes.add(a);
                genes.add(b);
            }
        }
        if (descending>0) warnings.add("WARNING. CICERO 0.3.0 treats "+descending+
                " descending reference pairs as self-pairs of the second partner. Check the supplied order.");
        Map<String,Interval> map=new HashMap<>();
        int replaced=0;
        try (var reader=FollowupSupport.textReader(itds)) {
            String line;
            while ((line=reader.readLine())!=null) {
                String[] fields=line.split("\t",-1);
                // The archived KMT2A line contains spaces instead of tabs. The original
                // parser never registers that symbol. Preserve this only for the pinned file.
                if (fields.length==1 && line.startsWith("KMT2A ") && FollowupSupport.hash(itds)
                        .equals("ff1b23f03ee72871b30a66d981a3edb236f0b28f95a40196beb5ea7c6afd5d65")) {
                    warnings.add("WARNING. The GRCh37-lite 0.2.0 reference uses spaces on its KMT2A row. "
                            +"CICERO 0.3.0 ignores that interval. Check the original before interpreting KMT2A.");
                    continue;
                }
                check(fields.length>=4,"Expected gene, chromosome, start and end in --known-itds");
                String gene=cell(fields[0],"ITD gene");
                cell(fields[1],"ITD chromosome");
                long start=integer(fields[2],"ITD start"),end=integer(fields[3],"ITD end");
                check(start<end,"Expected ITD start below end");
                if (map.put(gene,new Interval(start,end))!=null) replaced++;
            }
        }
        if (replaced>0) warnings.add("WARNING. "+replaced+" ITD intervals were replaced by later rows for the same gene.");
        if (known.isEmpty() || map.isEmpty())
            warnings.add("WARNING. An empty prior table disables that source of evidence. Check the selected genome build.");
        return new Prior(known,genes,map);
    }

    private static Side side(Map<String,String> f,String s) throws IOException {
        long pos=integer(f.get("pos"+s),"pos"+s);
        if (s.equals("B")) {
            String adjusted=f.get("sv_posB_adjusted");
            int comma=adjusted.indexOf(',');
            if (comma>0 && adjusted.substring(0,comma).matches("[0-9]+"))
                pos=integer(adjusted.substring(0,comma),"adjusted position B");
        }
        return new Side(cell(f.get("gene"+s),"gene"+s),cell(f.get("chr"+s),"chr"+s),pos,
                cell(f.get("ort"+s),"ort"+s),f.get("feature"+s),integer(f.get("reads"+s),"reads"+s),
                number(f,"match"+s,false),number(f,"repeat"+s,true),
                number(f,"coverage"+s,false),number(f,"ratio"+s,true));
    }

    static List<Event> events(Path input,List<String> warnings) throws IOException {
        var result=new ArrayList<Event>();
        int repeated=0;
        String sample=null;
        try (var reader=FollowupSupport.textReader(input)) {
            String line=reader.readLine();
            check(line!=null,"Missing annotated frame header");
            List<String> names=List.of(line.split("\t",-1));
            check(new HashSet<>(names).size()==names.size() && !names.contains(""),"Duplicate or empty frame column");
            for (String name:REQUIRED) check(names.contains(name),"Missing frame column "+name);
            while ((line=reader.readLine())!=null) {
                String[] row=line.split("\t",-1);
                check(row.length==names.size(),"Unexpected width in frame table at data row "+(result.size()+1));
                if (names.equals(Arrays.asList(row))) { repeated++; continue; }
                Map<String,String> fields=new HashMap<>();
                for (int i=0;i<row.length;i++) fields.put(names.get(i),row[i]);
                cell(fields.get("sample"),"sample");
                if (sample==null) sample=fields.get("sample");
                check(sample.equals(fields.get("sample")),"Rank each sample in a separate file");
                cell(fields.get("type"),"type");
                cell(fields.get("sv_ort"),"sv_ort");
                try {
                    result.add(new Event(result.size()+1,fields,side(fields,"A"),side(fields,"B")));
                } catch (IOException | IllegalArgumentException ex) {
                    throw new IOException("Frame data row "+(result.size()+1)+". "+ex.getMessage(),ex);
                }
            }
        }
        if (repeated>0) warnings.add("WARNING. Ignored "+repeated+" repeated frame headers. Decision rows count data only.");
        return result;
    }

    // Format the binary double at the precision used in the released report.
    private static String rounded(double value,int places) {
        return new BigDecimal(value).setScale(places,RoundingMode.HALF_EVEN).toPlainString();
    }

    static void write(Path dir,List<Event> events,List<Event> ranked) throws IOException {
        try (var finalRows=Files.newBufferedWriter(dir.resolve("final_fusions.txt"))) {
            finalRows.write(String.join("\t",FINAL)+"\n");
            for (Event e:ranked) {
                StringJoiner row=new StringJoiner("\t");
                for (String key:FINAL) row.add(switch (key) {
                    case "posB" -> Long.toString(e.b.pos());
                    case "repeatA" -> rounded(e.a.repeat(),3);
                    case "repeatB" -> rounded(e.b.repeat(),3);
                    case "ratioA" -> rounded(e.a.ratio(),3);
                    case "ratioB" -> rounded(e.b.ratio(),3);
                    case "score" -> rounded(e.score,2);
                    case "rating" -> e.rating;
                    case "medal" -> Integer.toString(e.medal);
                    case "functional effect" -> e.effect();
                    case "frame" -> e.frame;
                    default -> e.fields.getOrDefault(key,"");
                });
                finalRows.write(row+"\n");
            }
        }
        try (var audit=Files.newBufferedWriter(dir.resolve("decisions.tsv"))) {
            audit.write("row\tdecision\tscore\tinitial_rating\trating\tmedal\tduplicate_of\trank\tposB\n");
            for (Event e:events) {
                boolean dup=e.duplicateOf!=0;
                String decision=dup?"DUPLICATE":e.rank>0?"KEEP":"BAD";
                audit.write(e.row+"\t"+decision+"\t"+(dup?"":Double.toString(e.score))+"\t"+e.initial+"\t"+
                        e.rating+"\t"+(dup?"":Integer.toString(e.medal))+"\t"+(dup?Integer.toString(e.duplicateOf):"")
                        +"\t"+(e.rank==0?"":Integer.toString(e.rank))+"\t"+e.b.pos()+"\n");
            }
        }
    }
}
