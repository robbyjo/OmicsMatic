/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.regex.*;

/** Exact-ID retrieval and numerical summaries of human transcript FASTA records. */
final class SeqinrReference {
    private SeqinrReference() {}
    private static final Pattern ENST=Pattern.compile("(ENST[0-9]+)[.][0-9]+");
    private static final String BASES="acgt";
    private static final String AMBIGUOUS="mkryvhdb";
    private static final String[] OPTIONS={"ac","gt","ag","ct","acg","act","agt","cgt"};

    static List<String> ids(Path file) throws IOException {
        var result=new LinkedHashSet<String>();
        try (BufferedReader r=FollowupSupport.textReader(file)) {
            if (!"transcript".equals(r.readLine()))
                throw new IOException("Use a one-column TSV with the header transcript");
            for (String s;(s=r.readLine())!=null;) {
                checkName(s);
                if (!result.add(s)) throw new IOException("Duplicate requested transcript ID "+s);
            }
        }
        if (result.isEmpty()) throw new IOException("Supply at least one transcript ID");
        return List.copyOf(result);
    }

    private static void checkName(String s) throws IOException {
        if (s.isBlank() || s.chars().anyMatch(c->Character.isWhitespace(c)||Character.isISOControl(c)))
            throw new IOException("Expected a nonblank transcript identifier without whitespace");
    }

    // Default seqinr::GC excludes ambiguous codes. Its exact option apportions each
    // ambiguity using frequencies in this record, ignoring unavailable alternatives.
    static double gc(long[] n,boolean exact) {
        double at=n['a']+n['t'],gc=n['g']+n['c'];
        if (exact) {
            gc+=n['s'];
            at+=n['w'];
            for (int i=0;i<OPTIONS.length;i++) {
                long count=n[AMBIGUOUS.charAt(i)];
                if (count==0) continue;
                double numerator=0,other=0;
                for (char c:OPTIONS[i].toCharArray()) {
                    if (c=='g'||c=='c') numerator+=n[c];
                    else other+=n[c];
                }
                double denominator=numerator+other;
                if (denominator>0) {
                    gc+=count*numerator/denominator;
                    at+=count*other/denominator;
                }
            }
        }
        return gc+at==0?Double.NaN:gc/(gc+at);
    }

    private static String number(double v) { return Double.isNaN(v)?"NA":Double.toString(v); }

    private static final class Record {
        final long[] counts=new long[128];
        final long[][] position=new long[3][128];
        final String id;
        long length;
        Record(String id) { this.id=id; }
        void append(String line,long n) throws IOException {
            for (int i=0;i<line.length();i++) {
                char c=line.charAt(i);
                if (c>127 || c<33 || c==127)
                    throw new IOException("Unexpected whitespace or non-ASCII character in selected FASTA record at line "+n);
                c=Character.toLowerCase(c);
                counts[c]++;
                position[(int)(length%3)][c]++;
                length++;
            }
        }
        long called() {
            long n=0;
            for (int i=0;i<BASES.length();i++) n+=counts[BASES.charAt(i)];
            return n;
        }
        String stats() throws IOException {
            if (length==0) throw new IOException("Empty FASTA record for "+id);
            var values=new StringJoiner("\t");
            values.add(Long.toString(length)).add(Long.toString(called())).add(Long.toString(length-called()));
            values.add(number(gc(counts,false))).add(number(gc(counts,true)));
            for (long[] p:position) values.add(number(gc(p,false)));
            return values.toString();
        }
    }

    static Map<String,Long> analyze(Path fasta,List<String> ids,String names,Path out,List<String> warnings) throws IOException {
        boolean gencode=names.equals("gencode");
        if (!gencode && !names.equals("seqinr")) throw new IllegalArgumentException("Use --names gencode or seqinr");
        var selected=new HashSet<>(ids);
        var exact=new HashMap<String,Record>();
        var families=new HashMap<String,Set<String>>();
        for (String id:ids) {
            Matcher m=ENST.matcher(id);
            if (m.matches()) families.put(m.group(1),new TreeSet<>());
        }
        long scanned=0;
        try (var in=FollowupSupport.textReader(fasta)) {
            Record record=null;
            long n=0;
            for (String line;(line=in.readLine())!=null;) {
                n++;
                if (line.startsWith(";")||line.isEmpty()) continue;
                if (line.startsWith(">")) {
                    scanned++;
                    int end=line.indexOf(' ');
                    String name=line.substring(1,end<0?line.length():end);
                    int pipe=name.indexOf('|');
                    if (gencode && pipe>=0) name=name.substring(0,pipe);
                    checkName(name);
                    Matcher m=ENST.matcher(name);
                    if (m.matches() && families.containsKey(m.group(1))) families.get(m.group(1)).add(name);
                    record=null;
                    if (selected.contains(name)) {
                        record=new Record(name);
                        if (exact.putIfAbsent(name,record)!=null)
                            throw new IOException("More than one FASTA entry matches "+name+". Check --names and reference headers");
                    }
                } else if (scanned==0) throw new IOException("FASTA content before the first header at line "+n);
                else if (record!=null) record.append(line,n);
            }
        }
        if (scanned==0) throw new IOException("No FASTA headers found");
        long different=0,undefined=0,ambiguous=0,shortRecords=0;
        try (var table=Files.newBufferedWriter(out.resolve("transcripts.tsv"),StandardOpenOption.CREATE_NEW)) {
            table.write("transcript\tstatus\tother_versions\tlength\tcalled\tother\tgc\tgc_exact\tgc1\tgc2\tgc3\n");
            for (String id:ids) {
                Matcher m=ENST.matcher(id);
                var versions=new TreeSet<String>();
                if (m.matches()) versions.addAll(families.get(m.group(1)));
                versions.remove(id);
                String alternate=versions.isEmpty()?".":String.join(",",versions);
                Record v=exact.get(id);
                if (v==null) {
                    String status=versions.isEmpty()?"MISSING":"VERSION_MISMATCH";
                    if (!versions.isEmpty()) different++;
                    table.write(id+"\t"+status+"\t"+alternate+"\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tNA\n");
                } else {
                    table.write(id+"\tEXACT\t"+alternate+"\t"+v.stats()+"\n");
                    if (v.length<3) shortRecords++;
                    if (v.called()<v.length) ambiguous++;
                    if (v.called()==0) undefined++;
                }
            }
        }
        long absent=ids.size()-exact.size()-different;
        if (absent+different>0)
            warnings.add(absent+" absent IDs and "+different+" version mismatches. Supply the matching annotation release. No version substitution was performed.");
        if (shortRecords>0) warnings.add(shortRecords+" short records. Unavailable positions are NA because the original positional call cannot be evaluated.");
        if (ambiguous>0) warnings.add(ambiguous+" records contain non-ACGT characters. Default GC excludes them. Undefined fractions are NA.");
        warnings.add("GC1, GC2 and GC3 use offsets from the start of each transcript, including untranslated regions. No coding frame is inferred.");
        return Map.of("records",scanned,"requested",(long)ids.size(),"exact",(long)exact.size(),"missing",absent,
                "version_mismatches",different,"ambiguous",ambiguous,"undefined_gc",undefined,"short",shortRecords);
    }
}
