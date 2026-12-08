/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.reference.BlockCompressedIndexedFastaSequenceFile;
import htsjdk.samtools.reference.FastaSequenceIndex;
import htsjdk.samtools.reference.IndexedFastaSequenceFile;
import htsjdk.samtools.reference.ReferenceSequenceFile;
import htsjdk.samtools.util.GZIIndex;
import java.io.*;
import java.nio.file.*;
import java.util.*;

final class BayesDelInputs {
    record Key(String chr,int pos,String ref,String alt) {}
    record Query(int row,int altIndex,String id,String chrom,Key key) {}
    record Input(List<Query> queries,Map<Key,Hit> sites) {}
    static final class Hit {
        String reason;
        final String[] score={"NA","NA"},rank={"NA","NA"},pred={"NA","NA"};
        final String[] state={"no_score","no_score"};
        Hit(Key k) {
            if (!base(k.ref()) || !base(k.alt())) reason="unsupported_allele";
            else if (k.ref().equals(k.alt())) reason="ref_equals_alt";
        }
        String status(int m) {return reason==null?state[m]:reason;}
        private static boolean base(String nucleotide) {return nucleotide.length()==1 && "ACGT".contains(nucleotide);}
    }

    private BayesDelInputs() {}
    static String build(String value) throws IOException {
        return switch (value.toLowerCase(Locale.ROOT)) {
            case "hg19","grch37" -> "GRCh37"; case "hg38","grch38" -> "GRCh38";
            default -> throw new IOException("--build must specify GRCh37/hg19 or GRCh38/hg38.");
        };
    }
    static String chromosome(String input) throws IOException {
        if (input.isBlank() || input.chars().anyMatch(Character::isWhitespace)) throw new IOException("Empty or invalid chromosome name.");
        String chr=input.startsWith("chr")?input.substring(3):input;
        if (chr.isEmpty()) throw new IOException("Empty chromosome name.");
        return chr.equals("M")?"MT":chr;
    }
    static int position(String input) throws IOException {
        try {
            int n=Integer.parseInt(input);
            if (n>0) return n;
        } catch (NumberFormatException ignored) { }
        throw new IOException("Invalid one-based human genomic position '"+input+"'.");
    }
    static int column(String[] header,String... names) {
        for (int i=0;i<header.length;i++) {
            String key=header[i].replaceFirst("^#","");
            for (String name:names) if (key.equalsIgnoreCase(name)) return i;
        }
        return -1;
    }
    static int requireColumn(String[] header,String... names) throws IOException {
        int i=column(header,names);
        if (i<0) throw new IOException("Missing header field '"+names[0]+"'. Check the source type and table header.");
        return i;
    }

    @FunctionalInterface
    interface RowFields {
        void accept(String[] header,String[] fields,boolean vcf) throws IOException;
    }

    static Input read(Path path,String build) throws IOException {
        return read(path,build,null);
    }

    static Input read(Path path,String build,RowFields extra) throws IOException {
        if (!Files.exists(path)) throw new NoSuchFileException(path.toString());
        List<Query> queries=new ArrayList<>();Map<Key,Hit> sites=new LinkedHashMap<>();
        try (var in=FollowupSupport.textReader(path)) {
            String line=in.readLine();
            while (line!=null && line.startsWith("##")) {
                if (line.startsWith("##reference=") || line.startsWith("##contig=")) checkBuild(line,build);
                line=in.readLine();
            }
            if (line==null) throw new IOException("The variant table is empty.");
            String[] fields=line.split("\t",-1);
            String[] header=fields;
            boolean vcf=line.startsWith("#CHROM\tPOS\tID\tREF\tALT\t");
            int c=requireColumn(fields,"chrom","chr","chromosome"),p=requireColumn(fields,"pos","pos(1-based)","position"),
                    ref=requireColumn(fields,"ref"),alt=requireColumn(fields,"alt"),id=column(fields,"id");
            int max=Math.max(id,Math.max(Math.max(c,p),Math.max(ref,alt)));
            int row=0;
            while ((line=in.readLine())!=null) {
                row++;fields=line.split("\t",-1);
                if (fields.length<=max || (vcf && fields.length<8))
                    throw new IOException("Short variant row "+row+".");
                String chr=chromosome(fields[c]), reference=fields[ref].toUpperCase(Locale.ROOT);
                if (reference.isBlank() || fields[alt].isBlank()) throw new IOException("Empty REF/ALT on input row "+row+".");
                if (extra!=null) extra.accept(header,fields,vcf);
                int position=position(fields[p]),n=0;
                for (String alternate:fields[alt].split(",",-1)) {
                    if (alternate.isBlank()) throw new IOException("Empty alternate on input row "+row+".");
                    if ((queries.size()+1L)*512L>Runtime.getRuntime().maxMemory()/3)
                        throw new IOException("The expanded variant list exceeds the current Java heap. Split input by chromosome or increase heap.");
                    Key key=new Key(chr,position,reference,alternate.toUpperCase(Locale.ROOT));
                    queries.add(new Query(row,++n,id<0||fields[id].isEmpty()?".":fields[id],fields[c],key));
                    sites.computeIfAbsent(key,Hit::new);
                }
            }
        }
        if (queries.isEmpty()) throw new IOException("No query records below the variant header.");
        return new Input(queries,sites);
    }

    static void checkBuild(String source,String chosen) throws IOException {
        String s=source.toLowerCase(Locale.ROOT);
        boolean b37=s.contains("grch37") || s.contains("hg19") || s.contains("hs37d5");
        boolean b38=s.contains("grch38") || s.contains("hg38");
        if (b37 && chosen.equals("GRCh38") || b38 && chosen.equals("GRCh37"))
            throw new IOException("Source indicates a different genome assembly from --build "+chosen+": "+source+".");
    }

    static void reference(Path fasta,String build,Map<Key,Hit> sites,Map<String,String> hashes) throws IOException {
        Path fai=Path.of(fasta+".fai");
        checkBuild(fasta.getFileName().toString(),build);
        if (!Files.exists(fasta) || !Files.exists(fai)) throw new NoSuchFileException(!Files.exists(fasta)?fasta.toString():fai.toString());
        var index=new FastaSequenceIndex(fai);
        hashes.put(fai.toString(),FollowupSupport.hash(fai));
        boolean compressed=fasta.toString().endsWith(".gz") || fasta.toString().endsWith(".bgz");
        Path gzi=Path.of(fasta+".gzi");
        if (compressed && !Files.exists(gzi)) throw new NoSuchFileException(gzi.toString());
        if (compressed) hashes.put(gzi.toString(),FollowupSupport.hash(gzi));
        hashes.put(fasta.toString(),FollowupSupport.hash(fasta));
        Map<String,String> contigs=new HashMap<>();
        for (var entry:index) {
            String chr=chromosome(entry.getContig());
            if (contigs.put(chr,entry.getContig())!=null) throw new IOException("Ambiguous FASTA chromosome aliases for "+chr+".");
        }
        try (ReferenceSequenceFile reader=compressed?new BlockCompressedIndexedFastaSequenceFile(fasta,index,GZIIndex.loadIndex(gzi))
                :new IndexedFastaSequenceFile(fasta,index)) {
            for (var entry:sites.entrySet()) {
                Key key=entry.getKey(); Hit hit=entry.getValue();
                if (hit.reason!=null) continue;
                String seq=contigs.get(key.chr());
                if (seq==null) {hit.reason="reference_contig_absent";continue;}
                if (index.getIndexEntry(seq).getSize()<key.pos()) {hit.reason="outside_reference";continue;}
                String actual=reader.getSubsequenceAt(seq,key.pos(),key.pos()).getBaseString();
                if (!actual.equalsIgnoreCase(key.ref())) hit.reason="ref_mismatch";
            }
        }
    }
}
