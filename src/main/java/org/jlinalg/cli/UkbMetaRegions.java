/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.math.BigDecimal;
import java.nio.file.Path;
import java.util.*;
import java.util.regex.Pattern;
import static org.jlinalg.cli.AnalysisFileSupport.input;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** R047 multi-ancestry association regions, Supplementary Methods paragraph 213. */
final class UkbMetaRegions {
    private static final String HEADER="trait\tchrom\tpos\tid\tp";
    private static final BigDecimal LIMIT=new BigDecimal("5e-8");
    private static final long WINDOW=500_000, MHC_START=25_500_000, MHC_END=34_000_000;
    private static final Pattern DECIMAL=Pattern.compile(
            "[+-]?(?:[0-9]+(?:\\.[0-9]*)?|\\.[0-9]+)(?:[eE][+-]?[0-9]+)?");
    private static final Comparator<Hit> ORDER=Comparator.comparing(Hit::trait)
            .thenComparingInt(Hit::chrom).thenComparingLong(Hit::pos).thenComparing(Hit::id);

    private record Hit(String trait,int chrom,long pos,String id,String text,BigDecimal p) {
        boolean mhc() { return chrom==6 && pos>=MHC_START && pos<=MHC_END; }
        long left() { return mhc() ? MHC_START : Math.max(0,pos-WINDOW); }
        long right() { return mhc() ? MHC_END : pos+WINDOW; }
        String chromosome() { return chrom==23 ? "X" : chrom==24 ? "Y" : Integer.toString(chrom); }
    }

    private final List<Hit> hits=new ArrayList<>();
    private long inputRows,zeros,loci,tiedLoci,ties,mhcLoci;

    private UkbMetaRegions() {}

    static void run(Map<String,String> opts, Path dir, Map<String,Object> meta, List<String> warnings)
            throws Exception {
        var source=input(opts,"input");
        var regions=new UkbMetaRegions();
        regions.read(source.path());
        source.check();
        regions.write(dir,meta,warnings);
        meta.put("input_sha256",source.sha256());
        source.check();
    }

    private static boolean label(String text) {
        if (text.isBlank() || !text.equals(text.strip())) return false;
        for (int i=0;i<text.length();i++) {
            char c=text.charAt(i);
            if (Character.isISOControl(c) || c=='\uFFFD' || c=='\uFEFF' || c=='\u2028' || c=='\u2029')
                return false;
        }
        return true;
    }

    private static int chromosome(String name,long line) throws IOException {
        if (name.equals("X")) return 23;
        if (name.equals("Y")) return 24;
        try {
            int value=Integer.parseInt(name);
            if (value>=1 && value<=22 && name.equals(Integer.toString(value))) return value;
        } catch (NumberFormatException ignored) {}
        throw new IOException("Use chromosome 1 through 22, X or Y at line "+line);
    }

    private void read(Path file) throws IOException {
        try (var in=FollowupSupport.textReader(file)) {
            if (!HEADER.equals(in.readLine())) throw new IOException("Expected TSV header "+HEADER);
            for (String raw;(raw=in.readLine())!=null;) {
                long line=++inputRows+1;
                String[] v=raw.split("\t",-1);
                if (v.length!=5 || !label(v[0]) || !label(v[3]))
                    throw new IOException("Check trait, variant ID and column count at line "+line);
                int chrom=chromosome(v[1],line);
                long pos;
                BigDecimal p;
                try {
                    pos=Long.parseLong(v[2]);
                    if (pos<1 || pos>Long.MAX_VALUE-WINDOW || v[2].charAt(0)=='+')
                        throw new NumberFormatException();
                    if (!DECIMAL.matcher(v[4]).matches()) throw new NumberFormatException();
                    p=new BigDecimal(v[4]);
                    if (p.signum()<0 || p.compareTo(BigDecimal.ONE)>0) throw new NumberFormatException();
                } catch (NumberFormatException ex) {
                    throw new IOException("Supply a positive position and P in [0,1] at line "+line);
                }
                if (p.compareTo(LIMIT)>0) continue;
                if (p.signum()==0) zeros++;
                hits.add(new Hit(v[0],chrom,pos,v[3],v[4],p));
            }
        }
        if (inputRows==0) throw new IOException("Supply association rows after the TSV header");
        hits.sort(ORDER);
        for (int i=1;i<hits.size();i++) {
            if (ORDER.compare(hits.get(i-1),hits.get(i))==0)
                throw new IOException("Duplicate significant trait, chromosome, position and variant ID");
        }
    }

    private void write(Path dir,Map<String,Object> meta,List<String> warnings) throws IOException {
        try (var regions=output(dir,"loci.tsv","trait","chrom","start","end","pos","id","p","variants","mhc");
             var members=output(dir,"members.tsv","trait","chrom","start","end","pos","id","p",
                     "sentinel_pos","sentinel_id","sentinel_p","status")) {
            for (int from=0;from<hits.size();) {
                Hit first=hits.get(from),sentinel=first;
                long left=first.left(),right=first.right();
                boolean mhc=first.mhc();
                int to=from+1;
                // Left endpoints are monotone in position, including at both MHC boundaries.
                while (to<hits.size()) {
                    Hit h=hits.get(to);
                    if (h.chrom!=first.chrom || !h.trait.equals(first.trait) || h.left()>right) break;
                    right=Math.max(right,h.right());
                    mhc|=h.mhc();
                    // The sorted order already prefers lower position, then lexical ID, for ties.
                    if (h.p.compareTo(sentinel.p)<0) sentinel=h;
                    to++;
                }
                loci++;
                if (mhc) mhcLoci++;
                regions.printRecord(first.trait,first.chromosome(),left,right,sentinel.pos,sentinel.id,
                        sentinel.text,to-from,mhc ? 1 : 0);
                int equal=0;
                for (int i=from;i<to;i++) {
                    Hit h=hits.get(i);
                    String status="MEMBER";
                    if (h==sentinel) status="SENTINEL";
                    else if (h.p.compareTo(sentinel.p)==0) {
                        status="TIED";
                        equal++;
                    }
                    members.printRecord(h.trait,h.chromosome(),left,right,h.pos,h.id,h.text,
                            sentinel.pos,sentinel.id,sentinel.text,status);
                }
                if (equal>0) tiedLoci++;
                ties+=equal;
                from=to;
            }
        }
        long excluded=inputRows-hits.size();
        try (var summary=output(dir,"summary.tsv","input_rows","significant","excluded","loci",
                "tied_loci","ties","zero_p","mhc_loci")) {
            summary.printRecord(inputRows,hits.size(),excluded,loci,tiedLoci,ties,zeros,mhcLoci);
        }
        meta.put("input_rows",inputRows);
        meta.put("significant",hits.size());
        meta.put("excluded",excluded);
        meta.put("loci",loci);
        meta.put("tied_loci",tiedLoci);
        meta.put("ties",ties);
        meta.put("zero_p",zeros);
        meta.put("mhc_loci",mhcLoci);
        if (loci==0) warnings.add("NO_RESULT. No P values at or below 5e-8. Check the scale and input cohort.");
        if (zeros>0) warnings.add(zeros+" zero P values. Restore unrounded probabilities before ranking if available.");
        if (ties>0) warnings.add(tiedLoci+" loci have tied minima. Review members.tsv. "
                +"Lower position wins, then lexical variant ID.");
        if (mhcLoci>0) warnings.add("Significant centres in chr6:25500000-34000000 use that fixed interval. "
                +"Overlapping flanking windows can extend it. Check the assembly and boundary convention.");
    }
}
