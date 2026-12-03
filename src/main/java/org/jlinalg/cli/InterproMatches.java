/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.security.*;
import java.util.*;
import java.util.regex.Pattern;

/** Protein-level summaries of InterProScan 5 match records. All coordinates are one-based inclusive. */
final class InterproMatches {
    private InterproMatches() {}
    private static final Pattern MD5 = Pattern.compile("[a-fA-F0-9]{32}");
    private static final Pattern GO = Pattern.compile("(GO:[0-9]{7})(?:\\(([^()]+)\\))?");
    private static final Pattern IPR = Pattern.compile("IPR[0-9]{6}");
    private record Identity(String md5,int length) {}

    private static final class Protein {
        final Identity identity;
        final Set<String> applications = new TreeSet<>(), signatures = new HashSet<>(), entries = new TreeSet<>();
        final Map<String,Set<String>> go = new TreeMap<>();
        final TreeMap<Integer,Integer> intervals = new TreeMap<>();
        int matches;
        Protein(Identity identity) { this.identity=identity; }
        void cover(int start,int end) {
            var prev = intervals.floorEntry(start);
            if (prev!=null && prev.getValue()>=start-1) {
                start=prev.getKey();
                end=Math.max(end,prev.getValue());
                intervals.remove(start);
            }
            var next=intervals.ceilingEntry(start);
            while (next!=null && next.getKey()<=(long)end+1) {
                end=Math.max(end,next.getValue());
                intervals.remove(next.getKey());
                next=intervals.ceilingEntry(start);
            }
            intervals.put(start,end);
        }
    }
    private record Selection(String score,String terms) {}
    record Counts(long matches,int proteins,int unmatched,long goPairs,long pfamHits) {}

    private static void addProtein(Map<String,Protein> proteins,String id,MessageDigest digest,int length) throws IOException {
        if (length==0 || id.isEmpty()) throw new IOException("Empty FASTA sequence or identifier: "+id);
        var identity=new Identity(HexFormat.of().formatHex(digest.digest()),length);
        if (proteins.putIfAbsent(id,new Protein(identity))!=null) throw new IOException("Duplicate FASTA identifier: "+id);
    }

    private static LinkedHashMap<String,Protein> proteins(Path fasta) throws Exception {
        var result=new LinkedHashMap<String,Protein>();
        if (fasta==null) return result;
        try (var in=MajiqIntrons.reader(fasta)) {
            String id=null;
            MessageDigest md5=MessageDigest.getInstance("MD5");
            int length=0;
            for (String line;(line=in.readLine())!=null;) {
                if (line.startsWith(">")) {
                    if (id!=null) addProtein(result,id,md5,length);
                    id=line.substring(1).strip().split("\\s+",2)[0];
                    length=0;
                } else if (!line.isBlank()) {
                    if (id==null) throw new IOException("FASTA sequence before header");
                    String seq=line.strip().toUpperCase(Locale.ROOT);
                    for (int i=0;i<seq.length();i++) if (seq.charAt(i)<'A' || seq.charAt(i)>'Z')
                        throw new IOException("Unexpected protein residue in "+id+" at "+((long)length+i+1));
                    md5.update(seq.getBytes(StandardCharsets.US_ASCII));
                    length=Math.addExact(length,seq.length());
                }
            }
            if (id!=null) addProtein(result,id,md5,length);
            if (result.isEmpty()) throw new IOException("Empty protein FASTA");
        }
        return result;
    }

    private static boolean absent(String value) { return value.isEmpty() || value.equals("-"); }
    private static void write(Writer out,String... fields) throws IOException {
        out.write(String.join("\t",fields));
        out.write("\n");
    }

    static Counts summarize(Path tsv,Path fasta,Path results,boolean wheat,String extra) throws Exception {
        var proteins=proteins(fasta);
        var selections=new LinkedHashMap<String,Selection>();
        long matches=0,pfamHits=0;
        try (var in=MajiqIntrons.reader(tsv);
             var pfam=Files.newBufferedWriter(results.resolve("pfam-domains.tsv"))) {
            write(pfam,"protein","signature","description","start","end","score","interpro");
            String line;
            int number=0;
            while ((line=in.readLine())!=null) {
                number++;
                if (line.isBlank()) continue;
                try {
                    String[] f=line.split("\t",-1);
                    if (f.length!=11 && f.length!=13 && f.length!=14 && f.length!=15)
                        throw new IOException("Expected 11, 13, 14 or 15 columns; found "+f.length);
                    if (f[0].isBlank() || !MD5.matcher(f[1]).matches() || f[3].isBlank() || f[4].isBlank() || !"T".equals(f[9]))
                        throw new IOException("Invalid identifier, sequence digest, application, signature or match status");
                    var identity=new Identity(f[1].toLowerCase(Locale.ROOT),Integer.parseInt(f[2]));
                    int start=Integer.parseInt(f[6]), end=Integer.parseInt(f[7]);
                    if (start<1 || start>end || end>identity.length()) throw new IOException("Coordinates outside the protein");
                    Protein p=proteins.get(f[0]);
                    if (p==null) {
                        if (fasta!=null) throw new IOException("Protein absent from FASTA: "+f[0]);
                        proteins.put(f[0],p=new Protein(identity));
                    }
                    if (!p.identity.equals(identity)) throw new IOException("Sequence length or MD5 mismatch for "+f[0]);
                    String entry=f.length>=13 ? f[11] : "";
                    if (!absent(entry) && !IPR.matcher(entry).matches()) throw new IOException("Invalid InterPro accession "+entry);
                    p.matches++;
                    p.applications.add(f[3]);
                    p.signatures.add(f[3]+"\t"+f[4]);
                    if (!absent(entry)) p.entries.add(entry);
                    p.cover(start,end);
                    if (f[3].equals("Pfam")) {
                        write(pfam,f[0],f[4],f[5],f[6],f[7],f[8],entry);
                        pfamHits++;
                    }
                    String terms="";
                    if (f.length==15 || (f.length==14 && extra.equals("go"))) terms=f[13];
                    if (f.length==14 && extra.equals("auto") && !absent(f[13])) {
                        if (f[13].startsWith("GO:")) terms=f[13];
                        else throw new IOException("Specify --extra-column pathways or go for this 14-column table");
                    }
                    if (!absent(terms)) {
                        for (String token:terms.split("\\|",-1)) {
                            var m=GO.matcher(token);
                            if (!m.matches()) throw new IOException("Invalid GO term "+token);
                            Set<String> sources=p.go.computeIfAbsent(m.group(1),k->new TreeSet<>());
                            if (m.group(2)!=null) Collections.addAll(sources,m.group(2).split(",",-1));
                        }
                    }
                    if (wheat && line.contains("GO:")) {
                        if (f.length<14 || (f.length==14 && extra.equals("pathways"))) throw new IOException("The wheat example expects a GO column");
                        // Reproduce the authors' text comparison, retaining the first row in a tie.
                        var previous=selections.get(f[0]);
                        if (previous==null || f[8].compareTo(previous.score())<0)
                            selections.put(f[0],new Selection(f[8],f[13]));
                    }
                    matches++;
                } catch (IOException | NumberFormatException e) {
                    throw new IOException("Match TSV line "+number+": "+e.getMessage(),e);
                }
            }
        }

        int unmatched=0;
        long goPairs=0;
        try (var summary=Files.newBufferedWriter(results.resolve("proteins.tsv"));
             var go=Files.newBufferedWriter(results.resolve("protein-go.tsv"))) {
            write(summary,"protein","md5","length","match_records","applications","distinct_signatures","interpro_entries","matched_span_residues");
            write(go,"protein","go_term","reported_sources");
            for (var item:proteins.entrySet()) {
                Protein p=item.getValue();
                long covered=p.intervals.entrySet().stream().mapToLong(e->(long)e.getValue()-e.getKey()+1).sum();
                write(summary,item.getKey(),p.identity.md5(),""+p.identity.length(),""+p.matches,
                        String.join("|",p.applications),""+p.signatures.size(),String.join("|",p.entries),""+covered);
                if (p.matches==0) unmatched++;
                for (var term:p.go.entrySet()) {
                    write(go,item.getKey(),term.getKey(),String.join(",",term.getValue()));
                    goPairs++;
                }
            }
        }
        if (wheat) try (var out=Files.newBufferedWriter(results.resolve("wheat-example-go.tsv"))) {
            for (var item:selections.entrySet()) write(out,item.getKey(),item.getValue().terms());
        }
        return new Counts(matches,proteins.size(),unmatched,goPairs,pfamHits);
    }
}
