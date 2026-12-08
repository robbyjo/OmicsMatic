/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;
import java.io.IOException;
import java.util.*;
import java.util.regex.*;

final class MantaVariant {
    record End(String chrom,int pos,String side,int low,int high) {
        boolean accepts(End other) {
            return chrom.equals(other.chrom) && side.equals(other.side) && (other.pos==pos || (other.pos>=low && other.pos<=high));
        }
    }
    private static final Pattern BREAKEND=Pattern.compile("^([^\\[\\]]*)([\\[\\]])([^\\[\\]]+):([0-9]+)\\2([^\\[\\]]*)$");
    final String id,type,mate,event,filter;
    final End first,second;
    final boolean knownSecond;
    final String issue;
    MantaVariant(String[] row) throws IOException {
        id=row[2]; filter=row[6];
        if (id.isBlank() || id.equals(".")) throw new IOException("Manta record lacks an ID at "+row[0]+":"+row[1]);
        Map<String,String> info=new HashMap<>();
        for (String term:row[7].split(";")) {
            if (term.equals(".") || term.isEmpty()) continue;
            int eq=term.indexOf('=');
            String key=eq<0?term:term.substring(0,eq);
            if (info.putIfAbsent(key,eq<0?"":term.substring(eq+1))!=null) throw new IOException("Repeated INFO/"+key+" in "+id);
        }
        int pos=positive(row[1]);
        String chrom=row[0], alt=row[4], ref=row[3];
        type=info.getOrDefault("SVTYPE","."); mate=info.getOrDefault("MATEID","."); event=info.getOrDefault("EVENT",".");
        String localSide=".",remoteSide=".",problem=null;
        String remoteChrom=chrom;
        int remotePos=pos;
        if (alt.contains(",")) problem="multiallelic";
        else if (type.equals("BND")) {
            Matcher m=BREAKEND.matcher(alt);
            if (!m.matches() || m.group(1).isEmpty()==m.group(5).isEmpty()) problem="unresolved_breakend_ALT";
            else {
                localSide=m.group(1).isEmpty()?"right":"left";
                remoteSide=m.group(2).equals("[")?"right":"left";
                remoteChrom=m.group(3); remotePos=positive(m.group(4));
                if (mate.equals(".") || mate.contains(",")) problem="missing_or_multiple_MATEID";
            }
        } else if (Set.of("DEL","DUP","INV","INS").contains(type)) {
            String end=info.get("END");
            if (end!=null && !end.equals(".")) remotePos=positive(end);
            else if (type.equals("DEL") && !alt.startsWith("<") && ref.length()>alt.length())
                remotePos=Math.toIntExact((long)pos+ref.length()-1);
            else if (!type.equals("INS")) problem="missing_interval_END";
            if (remotePos<pos) problem="END_before_POS";
            if (type.equals("DEL") || type.equals("INS")) { localSide="left"; remoteSide="right"; }
            if (type.equals("DUP") && alt.equals("<DUP:TANDEM>")) { localSide="right"; remoteSide="left"; }
            if (type.equals("INV") && info.containsKey("INV3")!=info.containsKey("INV5"))
                localSide=remoteSide=info.containsKey("INV3")?"left":"right";
        } else problem="unsupported_or_missing_SVTYPE";
        first=end(chrom,pos,localSide,info.get("CIPOS"));
        second=end(remoteChrom,remotePos,remoteSide,type.equals("BND")?null:info.get("CIEND"));
        knownSecond=problem==null || problem.equals("missing_or_multiple_MATEID");
        issue=problem;
    }
    private static int positive(String raw) throws IOException {
        try {
            int pos=Integer.parseInt(raw);
            if (pos>=1) return pos;
        } catch (NumberFormatException ignored) { }
        throw new IOException("Invalid 1-based VCF coordinate "+raw);
    }
    private End end(String chrom,int pos,String side,String ci) throws IOException {
        if (ci==null || ci.equals(".")) return new End(chrom,pos,side,pos,pos);
        String[] fields=ci.split(",",-1);
        if (fields.length!=2) throw new IOException("Expected two confidence offsets in "+id);
        int start=Integer.parseInt(fields[0]), stop=Integer.parseInt(fields[1]);
        if (start>stop) throw new IOException("Reversed confidence interval in "+id);
        return new End(chrom,pos,side,(int)Math.max(1L,Math.min(Integer.MAX_VALUE,(long)pos+start)),
                                     (int)Math.max(1L,Math.min(Integer.MAX_VALUE,(long)pos+stop)));
    }
    String pairing(MantaVariant b) {
        if (issue!=null) return issue;
        if (!type.equals("BND")) return "single_record";
        if (b==null) return "missing_mate_record";
        if (this==b || !b.type.equals("BND") || !b.mate.equals(id)) return "nonreciprocal_MATEID";
        if (b.issue!=null) return b.issue;
        if (!first.accepts(b.second) || !b.first.accepts(second)) return "discordant_mate_coordinates_or_sides";
        return first.pos==b.second.pos && b.first.pos==second.pos?"reciprocal_exact":"reciprocal_confidence";
    }
}
